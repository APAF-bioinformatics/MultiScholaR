# KIT-432 Part 2 (owner answers Q3 and VAL-1043): the annotation coverage rule of every gene-level clusterProfiler route.
# The annotated share of the tested genes (proteins) of each comparison is always shown; below 50 percent it warns;
# below 10 percent the run is refused before any test is run. Pure functions here: the share, the comparison against the
# floors, the refusal and the DRAFT sentences. The call from `processEnrichments()`, the attribute on its result and the
# notices of the run wait for KIT-418 (the kernel is changed after it lands).

#' The floors of the coverage rule, as exact fractions (numerator, denominator). Package constants, not settings
#' (KIT-429's `ENRICHMENT_SMALL_LIST_SIZE` is the precedent): identities and replay are unchanged. A share is compared
#' by integer cross-multiplication, never as a decimal (0.1 * 70 is not 7 in floating point).
#' @noRd
ENRICHMENT_COVERAGE_WARN_BELOW <- c(1L, 2L)

#' @noRd
ENRICHMENT_COVERAGE_REFUSE_BELOW <- c(1L, 10L)

#' Whether `annotated / tested` is strictly below a floor, on the exact fraction
#' @param annotated,tested Counts.
#' @param floor `c(numerator, denominator)`.
#' @noRd
enrichmentCoverageBelow <- function(annotated, tested, floor) {
    tested > 0 & as.numeric(annotated) * floor[[2L]] < floor[[1L]] * as.numeric(tested)
}

#' A share as percent with one decimal, cut (not rounded) so a share below a floor never prints at the floor
#' (0.0996 is "9.9", never "10.0")
#' @noRd
enrichmentCoveragePercent <- function(annotated, tested) {
    tenths <- (1000 * as.numeric(annotated)) %/% as.numeric(tested)
    sprintf("%.1f", tenths / 10)
}

#' The annotated share of each comparison and the judgement against the floors
#'
#' Numerator: the tested genes of the comparison that are in the term table after GO.db filtering, propagation and
#' aspect-root removal, `enrichmentGoTestable(term2gene, background)$universe` (the number the kernel tests on, not "has
#' a GO id in the table"). Denominator: the tested genes of the comparison. A comparison with no list in either
#' direction tests nothing and is not judged. Refusal (class `workflow_enrichment_coverage_too_low`, raised before any
#' test): the lowest judged share is strictly below 10 percent, unless a judged comparison has 0 annotated genes (the
#' kernel's own refusal, class `workflow_enrichment_no_identifiers`, keeps precedence and its message). Warning: a judged
#' share strictly below 50 percent.
#' @param term2gene The route's term table (term, gene), as `buildUniprotGoGeneSets()` returns it.
#' @param backgrounds Named list: each comparison's tested gene ids (after any organism filter).
#' @param has_list Logical vector named like `backgrounds`: whether the comparison has an up or a down list.
#' @param labels Optional named character vector of display names (default: the names).
#' @param noun `"genes"` or `"proteins"`.
#' @param strain_hint Whether the sentences add the strain-taxon hint (the UniProt route).
#' @return A list: `shares` (data frame `contrast`, `label`, `tested`, `annotated`, `share`, `percent`, `judged`,
#'   `warn`), `warn` (any judged comparison warns), `refused` (FALSE here: a refusal is raised, not returned),
#'   `floors`, `noun`.
#' @noRd
enrichmentCoverage <- function(term2gene, backgrounds, has_list, labels = NULL, noun = "genes", strain_hint = FALSE) {
    contrasts <- names(backgrounds)
    labels <- if (is.null(labels)) stats::setNames(contrasts, contrasts) else labels
    tested <- unname(vapply(backgrounds, function(ids) length(unique(as.character(ids))), 1L))
    annotated <- unname(vapply(backgrounds, function(ids) as.integer(enrichmentGoTestable(term2gene, ids)$universe),
        1L))
    judged <- unname(as.logical(has_list[contrasts])) & tested > 0L
    shares <- data.frame(contrast = contrasts, label = unname(labels[contrasts]), tested = tested,
        annotated = annotated, share = ifelse(tested > 0L, annotated / tested, NA_real_),
        percent = ifelse(tested > 0L, enrichmentCoveragePercent(annotated, pmax(tested, 1L)), NA_character_),
        judged = judged, stringsAsFactors = FALSE)
    shares$warn <- shares$judged & enrichmentCoverageBelow(shares$annotated, shares$tested,
        ENRICHMENT_COVERAGE_WARN_BELOW)
    coverage <- list(shares = shares, warn = any(shares$warn), refused = FALSE,
        floors = list(warn = ENRICHMENT_COVERAGE_WARN_BELOW, refuse = ENRICHMENT_COVERAGE_REFUSE_BELOW), noun = noun,
        strain_hint = isTRUE(strain_hint))
    listed <- shares[shares$judged, , drop = FALSE]
    if (!nrow(listed) || any(listed$annotated == 0L)) return(coverage)
    below <- listed[enrichmentCoverageBelow(listed$annotated, listed$tested, ENRICHMENT_COVERAGE_REFUSE_BELOW), ,
        drop = FALSE]
    if (nrow(below)) {
        lowest <- below[order(below$annotated / below$tested, seq_len(nrow(below))), , drop = FALSE][1L, ]
        rlang::abort(enrichmentCoverageRefusalSentence(lowest$label, noun, strain_hint),
            class = "workflow_enrichment_coverage_too_low", contrast = lowest$contrast, label = lowest$label,
            annotated = lowest$annotated, tested = lowest$tested, share = lowest$share, percent = lowest$percent)
    }
    coverage
}

#' The refusal sentence (DRAFT; the owner sets the final wording). A refused share is written "below 10 percent".
#' @noRd
enrichmentCoverageRefusalSentence <- function(label, noun = "genes", strain_hint = FALSE) {
    paste0(sprintf(paste("Below 10 percent of the %s in the comparison %s have a Gene Ontology annotation, which is too",
        "few for a meaningful enrichment (the limit is 10 percent), so no enrichment was run."), noun, label),
        if (isTRUE(strain_hint)) paste("", enrichmentCoverageStrainHint()) else "")
}

#' The strain-taxon hint of the UniProt route (DRAFT)
#' @noRd
enrichmentCoverageStrainHint <- function() {
    "UniProt files some genes under a strain, so try the strain's taxon in the Taxon field."
}

#' The notices of a coverage result: one share sentence per judged-or-not comparison and a warning per warned one (DRAFT)
#' @param coverage The value of `enrichmentCoverage()`.
#' @return `list(share, warning)`: character vectors.
#' @noRd
enrichmentCoverageNotices <- function(coverage) {
    shares <- coverage$shares
    noun <- coverage$noun
    share <- sprintf(paste("In comparison %s, %d of %d tested %s (%s percent) have a Gene Ontology annotation and make",
        "up the background; the other %s were left out of the lists and the background. The results describe these",
        "annotated %s only."), shares$label, shares$annotated, shares$tested, noun, shares$percent, noun, noun)
    warned <- shares[shares$warn, , drop = FALSE]
    warning <- sprintf(paste("In comparison %s, only %s percent of the tested %s have a Gene Ontology annotation. The",
        "results describe these annotated %s only, which are not a random sample of the genome.%s"), warned$label,
        warned$percent, noun, noun, if (isTRUE(coverage$strain_hint)) paste("", enrichmentCoverageStrainHint()) else "")
    list(share = share[shares$tested > 0L], warning = warning)
}

#' The coverage of one clusterProfiler-route kernel call (KIT-432): the tested ids of each comparison as `processEnrichments`
#' forms them (`enrichmentTestedRows`), whether the comparison has an up or a down list, and `enrichmentCoverage()` on them
#' @param da_results The `da_results_for_enrichment` object.
#' @param contrasts The `da_data` names.
#' @param significance_column,q_cutoff,up_cutoff,down_cutoff The kernel's list rules.
#' @param protein_id_column The id column.
#' @param term2gene The route's term table.
#' @param noun,strain_hint As `enrichmentCoverage()`.
#' @return The value of `enrichmentCoverage()`, or NULL while a record made before the rule is replayed
#'   (`workflowReplayRuleMarkers$enrichment_coverage`).
#' @noRd
enrichmentKernelCoverage <- function(da_results, contrasts, significance_column, q_cutoff, up_cutoff, down_cutoff,
                                     protein_id_column, term2gene, noun = "proteins", strain_hint = TRUE) {
    marker <- workflowReplayRuleMarkers$enrichment_coverage
    if (identical(getOption(marker$option), marker$earlier)) return(NULL) # a record made before the rule replays without it
    backgrounds <- list()
    has_list <- logical()
    for (contrast in contrasts) {
        de_data <- da_results@da_data[[contrast]]
        if (is.null(de_data)) next
        rows <- enrichmentTestedRows(de_data, significance_column)$rows
        significant <- rows[rows[[significance_column]] < q_cutoff, , drop = FALSE]
        listed <- any(significant$log2FC > up_cutoff) || any(significant$log2FC < -down_cutoff)
        backgrounds[[contrast]] <- unique(as.character(rows[[protein_id_column]]))
        has_list[[contrast]] <- isTRUE(listed)
    }
    labels <- stats::setNames(enrichmentContrastDisplayNames(da_results@contrasts, names(backgrounds)), names(backgrounds))
    enrichmentCoverage(term2gene, backgrounds, has_list, labels, noun, strain_hint)
}
