# KIT-313 (VAL-550, VAL-554, VAL-555): the control rule of the design `first_pass_nulls` described by its assumption (the
# controls are the features that changed least in a first test of the groups, capped to a declared share), and the
# joint check of the estimated factors against the groups' design. Shared by every omic; the callers keep their own
# denominators and rounding. Nothing here changes today's rule: a request without the share runs the earlier rule, which
# is the share 0.75 with each caller's own rounding (the helpers reproduce it bit for bit, test T2).

#' The control rule every new record of the design `first_pass_nulls` names, whatever the share (VAL-550). The earlier
#' name, `first_pass_drop_top_25`, stays accepted for the records made before (`RUV_CONTROL_RULES`).
#' @noRd
RUV_FIRST_PASS_RULE <- "first_pass_least_changed"

#' The two declared parameters of the first-pass variant of a RUV declaration (KIT-313 3.1 item 3): the share of the
#' features kept as controls and the fewest controls kept. A request that carries the share selects the variant
#' (`workflowRequestOperation`); a request without it runs the earlier rule.
#' @noRd
RUV_FIRST_PASS_PARAMETERS <- c("ruv_first_pass_control_share", "ruv_first_pass_control_min")

#' The share of the earlier rule: the 75 percent of the features outside the 25 percent most significant.
#' @noRd
RUV_FIRST_PASS_EARLIER_SHARE <- 0.75

#' The default share and floor of each omic's first-pass variant, one row per omic (the operation's own name for the
#' omic), set by the validation run of KIT-313 section 5 (VAL-631 (1), selection a6fb38f4): no share qualified, so the share
#' stays the earlier rule's 0.75 in every omic with no cap; the floor is 20 in classic proteomics (S1) and in lipidomics and
#' metabolomics (S4) and none in DIA with limpa (S2) and transcriptomics (S3).
#' @return A data frame: `omic`, `share`, `min` (0 = no floor).
#' @noRd
ruvFirstPassDefaults <- function() {
    data.frame(omic = c("proteomics", "dia_limpa", "transcriptomics", "lipidomics", "metabolomics"),
        share = RUV_FIRST_PASS_EARLIER_SHARE, min = c(20L, 0L, 0L, 20L, 20L), stringsAsFactors = FALSE)
}

#' The omic key of the default table (`ruvFirstPassDefaults`) of a RUV step's registry name; NA for another step.
#' @noRd
ruvFirstPassOmicOfOperation <- function(name) {
    switch(name, `normalization-ruv` = "proteomics", protein_ruv_covariates = "dia_limpa", trx_ruv_grid = "transcriptomics",
        lipid_ruv = "lipidomics", metab_ruv = "metabolomics", NA_character_)
}

#' Whether the replayed record was made under the current first-pass rule (the replay marker `ruv_first_pass_controls`,
#' KIT-187 idiom): FALSE only while a record made before KIT-313 replays, which runs the earlier rule: no check, no warning, no refusal
#' (VAL-554 O-5). A live run has no option set and is current.
#' @noRd
ruvFirstPassCurrent <- function() {
    marker <- workflowReplayRuleMarkers$ruv_first_pass_controls
    !identical(getOption(marker$option), marker$earlier)
}

#' The request of a first-pass RUV step with the variant's parameters (KIT-313 3.1 item 3): a request of the design
#' `first_pass_nulls` that carries no share gets the omic's default share and floor, unless a record made before KIT-313
#' replays (`ruvFirstPassCurrent`), which keeps the earlier rule. A request that carries the share gets the default
#' floor when it gives none. On DIA with limpa the control rule `first_pass_drop_top_25` becomes
#' `first_pass_least_changed` with the share. Every other request is returned as it came.
#' @param name The step's registry name (`workflowOperationEntry(...)$name`).
#' @param parameters The request's parameters.
#' @return `parameters`, with `ruv_first_pass_control_share` and `ruv_first_pass_control_min` added where they apply.
#' @noRd
ruvFirstPassRequest <- function(name, parameters) {
    omic <- ruvFirstPassOmicOfOperation(name)
    if (is.na(omic)) return(parameters)
    limpa <- identical(omic, "dia_limpa")
    first_pass <- if (limpa) parameters[["ruv_control_rule", exact = TRUE]] %in% c("first_pass_drop_top_25", RUV_FIRST_PASS_RULE) else
        identical(parameters[["ruv_design", exact = TRUE]], "first_pass_nulls")
    if (!isTRUE(first_pass)) return(parameters)
    given <- !is.null(parameters[["ruv_first_pass_control_share", exact = TRUE]])
    if (!given && !ruvFirstPassCurrent()) return(parameters)
    defaults <- ruvFirstPassDefaults()
    defaults <- defaults[defaults$omic == omic, , drop = FALSE]
    if (!given) parameters$ruv_first_pass_control_share <- defaults$share
    if (is.null(parameters[["ruv_first_pass_control_min", exact = TRUE]])) parameters$ruv_first_pass_control_min <- defaults$min
    if (limpa) parameters$ruv_control_rule <- RUV_FIRST_PASS_RULE
    parameters
}

#' Refuse a first-pass parameter that is not a share of the features and a whole floor, or that comes with another
#' design (the parameters belong to the design `first_pass_nulls` only).
#' @param parameters The declaration's parameters. @param first_pass Whether the request's design is `first_pass_nulls`.
#' @return `list(share, min)`, both NULL for a request without the share (the earlier rule).
#' @noRd
ruvFirstPassParameters <- function(parameters, first_pass) {
    share <- parameters[["ruv_first_pass_control_share", exact = TRUE]]
    floor <- parameters[["ruv_first_pass_control_min", exact = TRUE]]
    invalid <- function(message) cli::cli_abort(message, class = "workflow_execution_invalid", call = NULL)
    if (is.null(share) && is.null(floor)) return(list(share = NULL, min = NULL))
    if (!isTRUE(first_pass)) invalid("ruv_first_pass_control_share and ruv_first_pass_control_min belong to the design first_pass_nulls only")
    if (!checkmate::test_number(share, lower = 0, upper = 1, finite = TRUE) || share <= 0) {
        invalid("ruv_first_pass_control_share is a share of the features above 0 and at most 1")
    }
    floor <- floor %||% 0L
    if (!checkmate::test_count(floor)) invalid("ruv_first_pass_control_min is a whole number of 0 or more")
    list(share = as.numeric(share), min = as.integer(floor))
}

#' The number of controls the first-pass rule keeps (KIT-313 3.1 item 2): `min(tested, max(floor, keep))`, where `keep`
#' is the caller's own rounding of the share. Counts are taken with a tolerance, so a declared 0.07 of 100 gives 7.
#' @param tested The number of features with a first-pass p-value (the caller's denominator).
#' @param share The share of the features kept as controls.
#' @param floor The fewest controls kept (0 = no floor), never above `tested`.
#' @param rounding `"ceiling"`: `ceiling(share * tested)` (lipidomics, metabolomics, classic proteomics, DIA with limpa);
#'   `"complement"`: `tested - ceiling((1 - share) * tested)` (transcriptomics, which drops the most significant genes).
#' @return A whole number.
#' @noRd
ruvFirstPassKeepCount <- function(tested, share, floor = 0L, rounding = c("ceiling", "complement")) {
    rounding <- match.arg(rounding)
    checkmate::assert_count(tested)
    checkmate::assert_number(share, lower = 0, upper = 1)
    checkmate::assert_count(floor)
    tolerance <- 1e-9
    keep <- if (identical(rounding, "ceiling")) ceiling(share * tested - tolerance) else tested - ceiling((1 - share) * tested - tolerance)
    as.integer(min(tested, max(floor, keep, 0L)))
}

#' The first-pass controls by rank (lipidomics, metabolomics, classic proteomics, DIA with limpa): the features with the
#' largest p-values, ties in row order, a feature without a p-value is none. At the share 0.75 and no floor this is the
#' earlier rule, `rank(p, ties.method = "first") > 0.25 * n`.
#' @param p The first-pass p-values (NA for a feature not tested).
#' @param share,floor `NULL` for the earlier rule, else `ruvFirstPassParameters`' values.
#' @return A logical vector over `p`.
#' @noRd
ruvFirstPassRankControls <- function(p, share = NULL, floor = NULL) {
    tested <- sum(is.finite(p))
    keep <- ruvFirstPassKeepCount(tested, share %||% RUV_FIRST_PASS_EARLIER_SHARE, floor %||% 0L, "ceiling")
    controls <- rank(p, ties.method = "first", na.last = "keep") > tested - keep
    controls[is.na(controls) | !is.finite(p)] <- FALSE
    unname(controls)
}

# ------------------------------------------------------------------------------------------------
# The joint check of the estimated factors against the groups (VAL-554 O-4).
# ------------------------------------------------------------------------------------------------

#' An orthonormal basis of the column space of a matrix, by its singular vectors (columns with a singular value above
#' the numerical rank's tolerance).
#' @noRd
ruvOrthonormalBasis <- function(x) {
    if (!NCOL(x)) return(matrix(0, NROW(x), 0L))
    decomposition <- svd(x)
    rank <- sum(decomposition$d > max(dim(x)) * .Machine$double.eps * max(decomposition$d, 0))
    decomposition$u[, seq_len(rank), drop = FALSE]
}

#' The centred indicator columns of the groups (the design the factors are compared with).
#' @noRd
ruvGroupIndicators <- function(group) {
    group <- factor(group)
    indicators <- stats::model.matrix(~ 0 + group)
    scale(indicators, center = TRUE, scale = FALSE)
}

#' The first canonical correlation of the estimated factors with the groups (KIT-313 3.2): the largest singular value of
#' the product of orthonormal bases of the centred W columns and the centred group indicator columns. At one factor it
#' is the multiple correlation of that factor with the groups (the statistic of `ruvFactorGroupAssociations`); with
#' more it is at least the largest of them, and 1 when the factors span a contrast of the groups.
#' @param W The factors, samples in rows (a matrix or a data frame), without missing values.
#' @param group The group of each row.
#' @return One number in [0, 1]; 0 when W or the groups' design has no column space.
#' @noRd
ruvFactorDesignCorrelation <- function(W, group) {
    W <- as.matrix(W)
    stopifnot(nrow(W) == length(group), !anyNA(W), !anyNA(group))
    factors <- ruvOrthonormalBasis(scale(W, center = TRUE, scale = FALSE))
    design <- ruvOrthonormalBasis(ruvGroupIndicators(group))
    if (!ncol(factors) || !ncol(design)) return(0)
    min(1, max(svd(crossprod(factors, design), nu = 0L, nv = 0L)$d))
}

#' The fixed seed of the reference's draws (recorded with it).
#' @noRd
RUV_DESIGN_REFERENCE_SEED <- 20261204L

#' The reference of a factor set unrelated to the groups (KIT-313 3.2, outside the calibrated domain): the 95th
#' percentile of the largest canonical correlation between a uniformly random `k`-dimensional subspace of the centred
#' sample space and the groups' design, by 2,000 fixed-seed draws under a fixed RNG kind; the caller's random stream
#' is left as it was. A conservative chance reference (RUVs and RUV-III factors are pushed away from the groups), and it
#' approaches 1 as `k` nears the samples less the groups, where no warning is possible.
#' @param group The group of each sample. @param k The number of factors, a whole number of 1 or more.
#' @param draws The number of random subspaces. @param level The percentile.
#' @return One number in [0, 1].
#' @noRd
ruvDesignCorrelationReference <- function(group, k, draws = 2000L, level = 0.95) {
    group <- factor(group)
    n <- length(group)
    design <- ruvOrthonormalBasis(ruvGroupIndicators(group))
    if (k < 1L || !ncol(design) || k + ncol(design) >= n) return(1)
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
        if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(),
            inherits = FALSE)) rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
    set.seed(RUV_DESIGN_REFERENCE_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    drawn <- vapply(seq_len(draws), function(i) {
        random <- ruvOrthonormalBasis(scale(matrix(stats::rnorm(n * k), n, k), center = TRUE, scale = FALSE))
        min(1, max(svd(crossprod(random, design), nu = 0L, nv = 0L)$d))
    }, numeric(1L))
    unname(stats::quantile(drawn, level, type = 7))
}

#' The value that the largest of k factors unrelated to the groups stays under in `level` of draws (VAL-833): each draw is
#' k random factors (as `ruvDesignCorrelationReference` draws them), each factor's association with the groups is its
#' own multiple correlation with the group indicators, and the draw's value is the largest of the k. For k = 1 this is
#' `ruvDesignCorrelationReference(group, 1)`. Same seed and RNG restore.
#' @param group The group of each sample. @param k The number of factors. @param draws,level As the reference's.
#' @noRd
ruvMaxFactorAssociationReference <- function(group, k, draws = 2000L, level = 0.95) {
    if (k <= 1L) return(ruvDesignCorrelationReference(group, 1L, draws = draws, level = level))
    group <- factor(group)
    n <- length(group)
    design <- ruvOrthonormalBasis(ruvGroupIndicators(group))
    if (!ncol(design) || k + ncol(design) >= n) return(1)
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
        if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else if (exists(".Random.seed", envir = globalenv(),
            inherits = FALSE)) rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
    set.seed(RUV_DESIGN_REFERENCE_SEED, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    drawn <- vapply(seq_len(draws), function(i) {
        random <- ruvOrthonormalBasis(scale(matrix(stats::rnorm(n * k), n, k), center = TRUE, scale = FALSE))
        min(1, max(sqrt(rowSums(crossprod(random, design)^2))))
    }, numeric(1L))
    unname(stats::quantile(drawn, level, type = 7))
}

#' The limits of the joint check, one row per stratum (KIT-313 3.2): the cells of samples per group, groups and k the
#' RUV simulators produced, per omic and estimator, with the bounds set on the setting runs and the outcome of the
#' acceptance runs. Set by KIT-313 section 5 on the shipped share (0.75) only (VAL-631 (2), VAL-636, confirmed by the owner,
#' VAL-643 (2)): bounds from setting run 47519364701 (limits sha256 cf34af64, script 871101c2, seed table 8c5b556b),
#' outcomes from acceptance run 47528887122 (accepted limits sha256 d2bee112, selection a6fb38f4; VAL-639, VAL-640).
#' 29 of the 32 rows were accepted. The 3 rejected rows (lipidomics and metabolomics 6 per group x 2 groups, k = 2;
#' transcriptomics 6 x 2, k = 3) are kept with the outcome "rejected": they ship neither as a refusal nor as a warning
#' (5.3, 5.5 item 4, P9), and `ruvDesignCorrelationStratum` does not use them. No stratum has a warning domain (no
#' share of failing runs reached the marks; best detection 43.6 percent): `warn_above` is NA everywhere and the warning
#' outside the domain is the reference capped at `refuse_above`. Lipidomics and metabolomics share one set of rows (one
#' lipid-class simulator, S4). Strata below 1,000 null seeds have no row (VAL-617).
#' Owner decision VAL-644 (2): the transcriptomics 3 per group x 2 groups, k = 2 row applies to 3 per group only
#' (`max_samples_per_group` = 3; 18.4 percent of the acceptance runs of 6 or more per group exceed it, failing the 5 percent
#' rule), so a two-group k = 2 transcriptomics design with 4 or more per group is outside both domains.
#' The UVR-070 table (`ruvGroupAssociationThresholds`) is not this table and is not changed.
#' Each bound has its own domain and its own acceptance outcome (the split domain of 5.3): `warn_above` (NA = no warning
#' domain) with `warn_acceptance_outcome`, `refuse_above` (NA = no refusal domain) with `refuse_acceptance_outcome`.
#' @return A data frame: `omic`, `estimator` (`RUVs`, `RUV-III`), `samples_per_group`, `groups`, `k`, `warn_above`,
#'   `refuse_above`, `basis` (`simulator`), `setting_run`, `acceptance_run`, `warn_acceptance_outcome`,
#'   `refuse_acceptance_outcome`, `max_samples_per_group` (NA = no upper size; the largest smallest-group size the row applies
#'   to).
#' @noRd
ruvDesignCorrelationLimits <- function() {
    row <- function(omic, estimator, samples_per_group, groups, k, refuse_above, refuse_outcome, max_samples_per_group = NA_integer_) {
        data.frame(omic = omic, estimator = estimator, samples_per_group = samples_per_group, groups = groups, k = k,
            warn_above = NA_real_, refuse_above = refuse_above, basis = "simulator", setting_run = "47519364701",
            acceptance_run = "47528887122", warn_acceptance_outcome = NA_character_, refuse_acceptance_outcome = refuse_outcome,
            max_samples_per_group = max_samples_per_group, stringsAsFactors = FALSE)
    }
    rbind(
        row("dia_limpa", "RUV-III", 3L, 2L, 1L, 0.497475658976514, "accepted"),
        row("dia_limpa", "RUV-III", 6L, 2L, 1L, 0.468750366590998, "accepted"),
        row("dia_limpa", "RUV-III", 12L, 2L, 1L, 0.36191184562074, "accepted"),
        row("dia_limpa", "RUV-III", 6L, 3L, 1L, 0.550096407669065, "accepted"),
        row("dia_limpa", "RUV-III", 3L, 4L, 1L, 0.722395355942403, "accepted"),
        row("dia_limpa", "RUV-III", 3L, 6L, 1L, 0.743090608423232, "accepted"),
        row("lipidomics", "RUV-III", 6L, 2L, 2L, 0.102552729625634, "rejected"),
        row("lipidomics", "RUV-III", 12L, 2L, 2L, 0.0840833351588768, "accepted"),
        row("lipidomics", "RUV-III", 6L, 3L, 2L, 0.448350485099649, "accepted"),
        row("lipidomics", "RUV-III", 3L, 4L, 2L, 0.596796216878621, "accepted"),
        row("lipidomics", "RUV-III", 3L, 6L, 2L, 0.66616271679586, "accepted"),
        row("metabolomics", "RUV-III", 6L, 2L, 2L, 0.102552729625634, "rejected"),
        row("metabolomics", "RUV-III", 12L, 2L, 2L, 0.0840833351588768, "accepted"),
        row("metabolomics", "RUV-III", 6L, 3L, 2L, 0.448350485099649, "accepted"),
        row("metabolomics", "RUV-III", 3L, 4L, 2L, 0.596796216878621, "accepted"),
        row("metabolomics", "RUV-III", 3L, 6L, 2L, 0.66616271679586, "accepted"),
        row("proteomics", "RUV-III", 3L, 2L, 1L, 0.101556109701526, "accepted"),
        row("proteomics", "RUV-III", 3L, 2L, 3L, 0.0475601180565047, "accepted"),
        row("proteomics", "RUV-III", 6L, 2L, 1L, 0.0421145485735264, "accepted"),
        row("proteomics", "RUV-III", 6L, 2L, 3L, 0.0426116288456374, "accepted"),
        row("proteomics", "RUV-III", 12L, 2L, 1L, 0.0269630533629779, "accepted"),
        row("proteomics", "RUV-III", 6L, 3L, 1L, 0.0431848087494795, "accepted"),
        row("proteomics", "RUV-III", 3L, 4L, 1L, 0.0511914614943144, "accepted"),
        row("proteomics", "RUV-III", 3L, 6L, 1L, 0.0544546717769514, "accepted"),
        row("transcriptomics", "RUVs", 3L, 2L, 1L, 0.0813085063079291, "accepted"),
        row("transcriptomics", "RUVs", 3L, 2L, 2L, 0.0844785137323694, "accepted", 3L),
        row("transcriptomics", "RUVs", 6L, 2L, 1L, 0.038983914371981, "accepted"),
        row("transcriptomics", "RUVs", 6L, 2L, 3L, 0.0682859581791925, "rejected"),
        row("transcriptomics", "RUVs", 12L, 2L, 1L, 0.0230402416213663, "accepted"),
        row("transcriptomics", "RUVs", 6L, 3L, 1L, 0.0229641662982306, "accepted"),
        row("transcriptomics", "RUVs", 3L, 4L, 1L, 0.0210511264095935, "accepted"),
        row("transcriptomics", "RUVs", 3L, 6L, 1L, 0.0172788350168212, "accepted"))
}

#' The stratum that applies to a design for one bound (KIT-313 3.2, N-05; the split domain of 5.3): a design is inside that
#' bound's domain when its groups equal an accepted stratum's groups, its k is an accepted k and its smallest group is at
#' least the smallest accepted size; it then uses the accepted stratum with the largest samples per group not above its
#' own. A stratum is in a bound's domain when that bound is set (not NA) and its own acceptance outcome is "accepted".
#' @param limits `ruvDesignCorrelationLimits()`' shape.
#' @param omic,estimator,groups,k,samples_per_group The design's.
#' @param bound `warning` (`warn_above`) or `refusal` (`refuse_above`).
#' @return The one row of `limits` that applies, or NULL (outside that bound's domain).
#' @noRd
ruvDesignCorrelationStratum <- function(limits, omic, estimator, groups, k, samples_per_group, bound = c("warning", "refusal")) {
    bound <- match.arg(bound)
    value <- if (bound == "warning") "warn_above" else "refuse_above"
    outcome <- if (bound == "warning") "warn_acceptance_outcome" else "refuse_acceptance_outcome"
    # a row may name the largest smallest-group size it applies to (`max_samples_per_group`, NA = none; VAL-644 (2))
    within <- if (is.null(limits$max_samples_per_group)) TRUE else is.na(limits$max_samples_per_group) |
        samples_per_group <= limits$max_samples_per_group
    accepted <- limits[limits[[outcome]] %in% "accepted" & !is.na(limits[[value]]) & limits$omic %in% omic &
        limits$estimator %in% estimator & limits$groups %in% groups & limits$k %in% k &
        limits$samples_per_group <= samples_per_group & within, , drop = FALSE]
    if (!nrow(accepted)) return(NULL)
    accepted[which.max(accepted$samples_per_group), , drop = FALSE]
}

#' The inflation of the standard error of the difference between the first two groups when W joins the model, a
#' diagnostic recorded beside the check (sample level, no feature rows): the square root of the ratio of the contrast's
#' unscaled variance with and without W in the cell-means model.
#' @noRd
ruvDesignSeInflation <- function(W, group) {
    group <- factor(group)
    if (nlevels(group) < 2L || !NCOL(W)) return(NA_real_)
    design <- stats::model.matrix(~ 0 + group)
    contrast <- numeric(ncol(design))
    contrast[1:2] <- c(-1, 1)
    variance <- function(x) {
        inverse <- tryCatch(solve(crossprod(x)), error = function(e) NULL)
        if (is.null(inverse)) return(NA_real_)
        drop(t(contrast) %*% inverse[seq_along(contrast), seq_along(contrast), drop = FALSE] %*% contrast)
    }
    sqrt(variance(cbind(design, as.matrix(W))) / variance(design))
}

#' The joint check of one run's factors under the design `first_pass_nulls` (KIT-313 3.2; split domain of 5.3). Inside the
#' refusal domain `refuse_above` refuses; inside the warning domain `warn_above` warns; without a warning domain the
#' warning is the reference of a factor set unrelated to the groups, capped at `refuse_above` where a refusal domain
#' applies (so warn <= refuse). Every field is recorded; the signalling is `ruvSignalDesignCorrelation`.
#' @param W The run's factors (samples in rows), or NULL. @param group The group of each row of `W`.
#' @param omic `proteomics`, `dia_limpa`, `transcriptomics`, `lipidomics` or `metabolomics`.
#' @param estimator `RUVs`, `RUV-III` or `RUVg` (the earlier transcriptomics estimator: always outside the domain).
#' @param limits The limits table (`ruvDesignCorrelationLimits()`).
#' @return A list: `ruv_design_correlation`, `ruv_design_correlation_bound` (the warning bound that applied: the stratum's
#'   `warn_above`, or the reference, capped at `refuse_above` where only a refusal domain applies),
#'   `ruv_design_correlation_refuse_bound` (NA outside the refusal domain), `ruv_design_correlation_outcome`
#'   (`no_factors`, `not_computed`, `below_bound`, `warning`, `refusal`), `ruv_design_correlation_warning_domain` and
#'   `ruv_design_correlation_refusal_domain` (`inside`, `outside`), `ruv_design_correlation_groups`, `ruv_design_correlation_samples_per_group`, `ruv_design_se_inflation`.
#' @noRd
ruvDesignCorrelationCheck <- function(W, group, omic, estimator, limits = ruvDesignCorrelationLimits(), assay = NULL) {
    out <- list(ruv_design_correlation = NA_real_, ruv_design_correlation_bound = NA_real_, ruv_design_correlation_refuse_bound = NA_real_,
        ruv_design_correlation_outcome = "no_factors", ruv_design_correlation_warning_domain = NA_character_,
        ruv_design_correlation_refusal_domain = NA_character_,
        ruv_design_correlation_groups = NA_integer_, ruv_design_correlation_samples_per_group = NA_integer_,
        ruv_design_se_inflation = NA_real_)
    if (is.null(W) || !NCOL(W)) return(out)
    if (length(group) != NROW(W) || anyNA(group)) {
        out$ruv_design_correlation_outcome <- "not_computed"
        return(out)
    }
    W <- as.matrix(W)
    value <- ruvFactorDesignCorrelation(W, group)
    sizes <- table(group)
    out$ruv_design_correlation <- value
    out$ruv_design_correlation_groups <- length(sizes)
    out$ruv_design_correlation_samples_per_group <- as.integer(min(sizes))
    out$ruv_design_se_inflation <- ruvDesignSeInflation(W, group)
    # a replay of a step recorded under this rule uses the bounds the step recorded, never the live limits table
    recorded <- ruvRecordedCheck(assay)
    if (!is.null(recorded)) {
        out[names(recorded)] <- recorded
        out$ruv_design_correlation_outcome <- if (!is.na(out$ruv_design_correlation_refuse_bound) &&
            value > out$ruv_design_correlation_refuse_bound) "refusal" else
            if (value > out$ruv_design_correlation_bound) "warning" else "below_bound"
        return(out)
    }
    domain <- function(bound) ruvDesignCorrelationStratum(limits, omic, estimator, length(sizes), ncol(W), min(sizes), bound)
    warning_stratum <- domain("warning")
    refusal_stratum <- domain("refusal")
    out$ruv_design_correlation_warning_domain <- if (is.null(warning_stratum)) "outside" else "inside"
    out$ruv_design_correlation_refusal_domain <- if (is.null(refusal_stratum)) "outside" else "inside"
    out$ruv_design_correlation_refuse_bound <- if (is.null(refusal_stratum)) NA_real_ else refusal_stratum$refuse_above
    out$ruv_design_correlation_bound <- if (!is.null(warning_stratum)) warning_stratum$warn_above else
        min(ruvDesignCorrelationReference(group, ncol(W)), out$ruv_design_correlation_refuse_bound, na.rm = TRUE)
    out$ruv_design_correlation_outcome <- if (!is.na(out$ruv_design_correlation_refuse_bound) &&
        value > out$ruv_design_correlation_refuse_bound) "refusal" else
        if (value > out$ruv_design_correlation_bound) "warning" else "below_bound"
    out
}

#' The signal of the joint check (KIT-313 3.2, 3.3): a classed warning `ruv_factors_follow_groups_warning` (also
#' `ruv_warning`) for a warning outcome, and for a refusal outcome the classed error `ruv_factors_follow_groups` with the
#' fields `value`, `bound`, `omic`, `share`, `k`, `samples_per_group` and `groups`. No call site runs the check at the earlier
#' rule (VAL-592: a record made before KIT-313 replays with no check, no warning and no field); the `ruvFirstPassCurrent`
#' condition on the refusal is kept as a defence only, so that the check can never refuse an earlier-rule replay.
#' @param check `ruvDesignCorrelationCheck`'s value.
#' @param omic The omic's name. @param share The first-pass share of the run (NA for the earlier rule).
#' @param k The number of factors. @param assay The assay's name where the omic has several, else NULL.
#' @return `check`, invisibly.
#' @noRd
ruvSignalDesignCorrelation <- function(check, omic, share = NA_real_, k = NA_integer_, assay = NULL) {
    outcome <- check$ruv_design_correlation_outcome
    where <- if (!is.null(assay)) sprintf(" (assay %s)", assay) else ""
    fields <- list(value = check$ruv_design_correlation, bound = if (identical(outcome, "refusal"))
        check$ruv_design_correlation_refuse_bound else check$ruv_design_correlation_bound, omic = omic, share = share, k = k,
        samples_per_group = check$ruv_design_correlation_samples_per_group, groups = check$ruv_design_correlation_groups)
    if (identical(outcome, "refusal") && ruvFirstPassCurrent()) {
        rlang::abort(sprintf(paste0("the estimated factors follow your groups%s: their canonical correlation with the groups is %.3f, ",
            "above the %.3f at which this design has been checked to lose the group differences; no differential result is made from them"),
            where, fields$value, fields$bound), class = "ruv_factors_follow_groups", !!!fields, call = NULL)
    }
    if (outcome %in% c("warning", "refusal")) {
        rlang::warn(sprintf(paste0("the estimated factors may follow your groups%s: their canonical correlation with the groups is %.3f, ",
            "above %.3f"), where, fields$value, check$ruv_design_correlation_bound),
            class = c("ruv_factors_follow_groups_warning", "ruv_warning"), !!!fields)
    }
    invisible(check)
}

#' The record fields of the first-pass variant of a RUV step: the rule, the share and floor (their own fields, REC-046
#' extended), the estimator, and the joint check's fields. Empty for a step of another design, so no other preset gains
#' a field (KIT-313 3.2, N-09).
#' @param check `ruvDesignCorrelationCheck`'s value. @param share,floor The variant's parameters.
#' @param estimator `RUVs`, `RUV-III` or `RUVg`.
#' Called at the current rule only (VAL-592): the earlier rule records none of these fields, so there is no "earlier" variant.
#' @noRd
ruvFirstPassRecordFields <- function(check, share, floor, estimator) {
    c(list(ruv_first_pass_control_share = share, ruv_first_pass_control_min = floor %||% 0L,
        ruv_first_pass_estimator = estimator, ruv_first_pass_variant = "least_changed"), check)
}

#' The replay markers of the first-pass rule a RUV declaration fixes (KIT-313 3.4): listed by the registry's declaration
#' of every RUV step, so that the replay reads them there (`workflowReplayRuleOptions`), and by the variants, so that the
#' step's record lists them. Other presets' identities and values do not move (`fixed` is not identity).
#' @param estimator Whether the omic estimates the first-pass factors by a method the marker names (transcriptomics).
#' @return A named list for a declaration's `fixed`.
#' @noRd
ruvFirstPassMarkerFixed <- function(estimator = FALSE) {
    markers <- workflowReplayRuleMarkers
    c(list(ruv_first_pass_controls = markers$ruv_first_pass_controls$current),
        if (estimator) list(ruv_first_pass_estimator = markers$ruv_first_pass_estimator$current))
}

#' The bounds a step recorded, for its replay (KIT-313, decision of 2026-12-05): the option
#' `MultiScholaR.ruv_first_pass_recorded_check` is set only while a recorded step replays (`workflowReplayRuleOptions`), a
#' list by assay name (`step` for a step with no assays) of the four fields that read the limits table. A live run has none.
#' @param assay The assay's name, or NULL. @return The assay's fields, or NULL.
#' @noRd
ruvRecordedCheck <- function(assay = NULL) {
    recorded <- getOption("MultiScholaR.ruv_first_pass_recorded_check")
    if (is.null(recorded)) return(NULL)
    entry <- recorded[[assay %||% "step"]]
    if (is.null(entry)) {
        rlang::abort(sprintf("the recorded step holds no check bounds for %s; it is not replayed against the current limits table",
            if (is.null(assay)) "the step" else sprintf("the assay %s", assay)), class = "ruv_first_pass_recorded_bounds_missing")
    }
    entry
}

#' Whether a recorded step ran the current first-pass rule (VAL-592): its outcomes name the control rule
#' `first_pass_least_changed` or carry the share.
#' @param step One step of an analysis record. @noRd
ruvFirstPassStepCurrent <- function(step) {
    o <- step$outcomes
    identical(unlist(o$ruv_control_rule)[1L], RUV_FIRST_PASS_RULE) || "ruv_first_pass_control_share" %in% names(o)
}

#' The bounds a recorded step holds (KIT-313): from its outcomes, one set per assay or one for the step; NULL for a step
#' that recorded none (a record made before the change).
#' @param step One step of an analysis record.
#' @return A list by assay name of the check's bound fields, or NULL.
#' @noRd
ruvFirstPassRecordedCheck <- function(step) {
    fields <- c("ruv_design_correlation_bound", "ruv_design_correlation_refuse_bound", "ruv_design_correlation_warning_domain",
        "ruv_design_correlation_refusal_domain")
    o <- step$outcomes
    value <- function(x) {
        x <- unlist(x)
        if (!length(x)) NA else x[[1L]]
    }
    numeric_fields <- fields[1:2]
    take <- function(get) {
        out <- lapply(stats::setNames(fields, fields), get)
        out[numeric_fields] <- lapply(out[numeric_fields], as.numeric)
        out[fields[3:4]] <- lapply(out[fields[3:4]], as.character)
        out
    }
    per_name <- paste0(fields[1L], "_per_assay")
    if (per_name %in% names(o)) {
        per_assay <- o[[per_name]]
        return(lapply(stats::setNames(names(per_assay), names(per_assay)), function(assay)
            take(function(field) value(o[[paste0(field, "_per_assay")]][[assay]]))))
    }
    if (!fields[1L] %in% names(o)) return(NULL)
    list(step = take(function(field) value(o[[field]])))
}

#' The names of the joint check's record fields (`ruvDesignCorrelationCheck`).
#' @noRd
ruvDesignCorrelationFieldNames <- function() names(ruvDesignCorrelationCheck(NULL, NULL, "", ""))
