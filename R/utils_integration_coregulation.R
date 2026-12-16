# KIT-436 stage B: the transcript-protein co-/anti-regulation view's data: pairing, calls, the 3 by 3 classification, the
# summary statistics, the colour limit and the within-cell order, as plain functions on the imported differential analysis
# (DA) tables of one comparison. The interactive view (KIT-438) and the static export (KIT-439) draw what
# `integrationCoregulation()` returns and compute nothing statistical themselves. The design is KIT-436's D1 to D13.

INTEGRATION_COREGULATION_TOP_N <- 50L
INTEGRATION_COREGULATION_MIN_PAIRS <- 10L
INTEGRATION_COREGULATION_MIN_AGREEMENT <- 10L
INTEGRATION_COREGULATION_LEVELS <- c("reference", "identifier", "gene_name", "other_name")
INTEGRATION_COREGULATION_CLASSES <- c("paired", "several_genes", "name_ambiguous", "several_protein_groups",
    "rna_name_not_unique", "no_key", "protein_only_measured", "rna_only_measured")

#' The 3 by 3 of the view (D5): columns left to right RNA lower, no evidence of change, higher; rows top to bottom protein
#' higher, no evidence of change, lower. Top right = both higher, bottom left = both lower, top left (RNA lower, protein
#' higher) and bottom right (RNA higher, protein lower) = opposite directions.
#' @return A data frame, one row per cell: `cell` (`rna_<state>_protein_<state>`), `rna`, `protein` (`up`, `none`,
#'   `down`), `row` and `column` (from 1, top left).
#' @noRd
integrationCoregulationCells <- function() {
    protein <- c("up", "none", "down")
    rna <- c("down", "none", "up")
    grid <- expand.grid(column = seq_along(rna), row = seq_along(protein))
    data.frame(cell = sprintf("rna_%s_protein_%s", rna[grid$column], protein[grid$row]), rna = rna[grid$column],
        protein = protein[grid$row], row = grid$row, column = grid$column, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------------------------------------------
# The strings (DRAFT: the owner sets the final wording; one WORDING-093 row each, K436-*).
# ---------------------------------------------------------------------------------------------------------------

#' The shared strings of the view (DRAFT WORDING FOR THE OWNER): cell and header words, class words, summary sentences,
#' caveats, notices and refusals. KIT-438 and KIT-439 add their own marked blocks beside it.
#' @return A named character vector.
#' @noRd
integrationCoregulationTexts <- function() {
    c(
        # KIT-436 stage B, DRAFT WORDING FOR THE OWNER (WORDING-093 rows K436-*): the neutral direction words (Q9).
        cor_view_name = "Co- and anti-regulation of transcripts and proteins",
        cor_col_rna_down = "RNA lower",
        cor_col_rna_none = "RNA: no evidence of change",
        cor_col_rna_up = "RNA higher",
        cor_row_protein_up = "Protein higher",
        cor_row_protein_none = "Protein: no evidence of change",
        cor_row_protein_down = "Protein lower",
        cor_band_none = "no evidence of change",
        # %s: tau on the log2 scale.
        cor_band_none_tau = "no evidence of a change larger than %s",
        cor_cell_rna_up_protein_up = "Changed in the same direction: higher in both",
        cor_cell_rna_down_protein_down = "Changed in the same direction: lower in both",
        cor_cell_rna_up_protein_down = "Changed in opposite directions: RNA higher, protein lower",
        cor_cell_rna_down_protein_up = "Changed in opposite directions: RNA lower, protein higher",
        cor_cell_rna_up_protein_none = "Called in RNA only: higher",
        cor_cell_rna_down_protein_none = "Called in RNA only: lower",
        cor_cell_rna_none_protein_up = "Called in protein only: higher",
        cor_cell_rna_none_protein_down = "Called in protein only: lower",
        cor_cell_rna_none_protein_none = "Called in neither layer",
        # %s: the groups with a positive coefficient, then the groups with a negative one.
        cor_caption_direction = "Higher means higher in %s than in %s.",
        cor_layer_rna = "Genes (RNA)",
        cor_layer_protein = "Protein groups",
        cor_class_paired = "paired one to one",
        cor_class_several_genes = "that match more than one gene, not drawn",
        cor_class_name_ambiguous = "that match more than one gene only through alternative gene names, not drawn",
        cor_class_several_protein_groups = "that match a gene or protein group that others also match, not drawn",
        cor_class_rna_name_not_unique = "whose gene name is shared by several genes, not drawn",
        cor_class_no_key = "with no gene name and no reference accession, not drawn",
        cor_class_protein_only_measured = "measured in protein only: no partner found in RNA",
        cor_class_rna_only_measured = "measured in RNA only: no partner found in protein",
        # %s: the layer, %d: the number of paired genes.
        cor_not_tested = "%s paired but not tested in the differential analysis: %d, not drawn",
        # %d: the fold changes beyond the limit.
        cor_clamped = "Fold changes beyond the colour limit, shown in the end colour: %d",
        # %s: the limit.
        cor_colour_limit = "The colour scale runs from -%s to %s (log2 fold change); values beyond it take the end colour.",
        cor_colour_note = paste("Protein fold changes are often smaller than RNA fold changes, so protein cells are often",
            "paler; both layers use the same colour scale, so equal colours mean equal changes."),
        # %d: tested pairs; %s: Pearson r, Spearman rho.
        cor_summary_correlation = "Correlation of the two log2 fold changes over %d tested pairs: Pearson r = %s, Spearman rho = %s.",
        # %d: genes called in both layers; higher in both, lower in both, RNA higher and protein lower, RNA lower and
        # protein higher.
        cor_summary_agreement_counts = paste("Genes called in both layers: %d. Higher in both: %d; lower in both: %d; RNA higher",
            "and protein lower: %d; RNA lower and protein higher: %d."),
        # %s: the observed agreement, the agreement expected if the two directions were independent, kappa.
        cor_summary_agreement = paste("Changed in the same direction: %s. Expected if the two directions were independent, given",
            "how many genes were higher in each layer: %s. Chance-corrected agreement (kappa): %s."),
        cor_summary_agreement_few = "Fewer than 10 genes are called in both layers, so only the counts are shown.",
        cor_not_defined = "not defined",
        # %d: tested pairs with a non-zero fold change in both layers; %s: same sign, expected by chance.
        cor_summary_sign = paste("Direction of the fold changes alone, over %d tested pairs: the same in %s; expected by chance",
            "%s. The sign of a change without evidence is close to a coin toss."),
        cor_caveat_fdr = paste("The false discovery rate (Benjamini-Hochberg) is controlled over each omic's whole list of tested",
            "features. It is not controlled within the paired genes or within any cell of the grid; the cells where both layers",
            "are called are intersections of two lists."),
        cor_caveat_independence = paste("Genes are not independent (operons, shared regulators, pathways), so no p-value or",
            "interval is given for the agreement or the correlations."),
        cor_caveat_shared_samples = paste("When RNA and protein come from the same biological samples, the two layers share",
            "sample-to-sample variation. For a gene with no true change the two estimation errors are then positively correlated,",
            "which raises agreement beyond what the group effect alone would give, most with few samples per group."),
        cor_caveat_attenuation = paste("The correlation of estimated fold changes is weakened by the noise of both estimates, so a",
            "low correlation is not by itself evidence of regulation after transcription, and correlations are not comparable",
            "between comparisons with different numbers of samples."),
        cor_caveat_selection = paste("Genes called in both layers are selected for strong effects in both; their agreement",
            "describes that selected set."),
        cor_caveat_not_random = paste("The paired genes are not a random sample of the genome: proteins that are not detected",
            "are mostly low-abundance ones."),
        cor_caveat_power = paste("The cells where one layer is called largely reflect the two layers' different power (number of",
            "samples, noise, detection), so a gene called in protein with no evidence in RNA is not evidence of regulation after",
            "transcription."),
        cor_caveat_mechanism = "The cell names describe the direction of change, not a shared mechanism.",
        # %s: the layer; %s: its threshold; %s: the view's threshold.
        cor_notice_alpha = "The differential analysis of %s used the threshold %s; this view uses %s for both layers.",
        # %s: RNA tau, protein tau.
        cor_notice_tau = paste("The fold-change threshold applied in the differential analysis differs between the layers: RNA",
            "%s, protein %s (log2). A call means evidence of a change larger than that threshold."),
        # %s: the layer.
        cor_notice_storey = paste("The differential analysis of %s was decided by Storey's q-value; this view calls both layers on",
            "the Benjamini-Hochberg adjusted p-value, so calls can differ from that tab."),
        # %s: RNA test, protein test.
        cor_notice_test = "The two differential analyses used different tests: RNA %s, protein %s.",
        # %s: RNA formula, protein formula.
        cor_notice_formula = "The two differential analyses used different models: RNA %s, protein %s.",
        # %s: RNA samples per group, protein samples per group.
        cor_notice_group_sizes = "The numbers of samples per group differ between the layers: RNA %s, protein %s.",
        cor_differs_from_results = paste("This view uses each omic's own model-based fold changes and the pairing rules of the",
            "caption; the Results tab's protein-against-RNA sentence uses group means, so the two can differ."),
        cor_refusal_views = paste("The co- and anti-regulation view needs both a proteomics and a transcriptomics data set in the",
            "import. Save both Summary tabs for integration, then import again."),
        # %s: the omic, the status the input records, the reason it records.
        cor_refusal_no_da = paste("The %s input holds no current differential analysis (recorded status: %s; %s). Run the",
            "differential analysis in that omic, save its Summary again, then import again. A model trained before the new import",
            "must be trained again before the Results and Record tabs and the factor filter work."),
        # %s: the omic, the reason the input records (saving again does not help until it is removed).
        cor_refusal_no_da_unavailable = paste("The %s input could not carry its differential analysis: %s. Saving the Summary again",
            "gives the same result until that is changed."),
        # %s: the comparison the caller asked for.
        cor_refusal_unknown_comparison = "%s is not a comparison both omics share",
        cor_refusal_pairing = paste("The pairing given was built from other feature tables than these layers (for example another",
            "import or another identifier version). Build it again from the current layers."),
        cor_refusal_settings = "The threshold must be a number between 0 and 1, and the colour limit a positive number.",
        # Stage B, the factor filter (D11); %1$s: the factor, %2$d: N.
        cor_filter_subset = paste("Subset: genes where the RNA or the protein is among the top %2$d features by absolute weight on",
            "%1$s. The counts, the grid and the statistics below describe this subset only."),
        # %d: genes kept with a weight in both layers, %d: those whose two weights have the same sign.
        cor_summary_weight_sign = "Of %d genes in the subset with both features in the model, %d have weights of the same sign.",
        cor_caveat_filter_selection = paste("The subset was chosen for the features' weights on one factor. What it shows describes",
            "that factor's selection and is not a statement about the whole data."),
        cor_filter_no_model = "No model has been trained.",
        cor_filter_stale = "The model was not trained on the current import; train it again.",
        # %s: the data sets the model lacks.
        cor_filter_missing_view = "The model does not hold both data sets (missing: %s).",
        # %s: the factor, the data set.
        cor_filter_no_factor = "The factor %s is not in the model's weights for %s.",
        cor_summary_sign_few = "Fewer than 10 genes have a fold change in both layers, so only the counts are shown.",
        # %s: RNA comparisons, protein comparisons.
        cor_refusal_no_comparison = paste("No comparison is the same in both omics (the same groups with the same coefficients).",
            "RNA: %s. Protein: %s. Add the comparison, in the same direction, to one omic's differential analysis."),
        # %s: the RNA comparison, the protein comparison.
        cor_refusal_reversed = "\"%s\" in RNA is the same groups the other way round as \"%s\" in protein.",
        # %s: the layer.
        cor_refusal_not_tested = paste("The %s differential analysis tested no feature for this comparison (for example no residual",
            "degree of freedom), so there are no p-values to call."),
        # %d: tested pairs, the bound.
        cor_refusal_too_few = "Only %d genes are paired and tested in both layers; at least %d are needed."
    )
}

# ---------------------------------------------------------------------------------------------------------------
# The layers: the imported inputs of the two omics as plain tables.
# ---------------------------------------------------------------------------------------------------------------

#' The two layers of the view from the imported inputs (D12): per layer the data set's feature table, its DA table (a table
#' of the store), the manifest's block, the manifest's sha256 and the RNA gene-name column.
#' @param manager The integration owner (`newIntegrationStateOwner`) after `importIntegrationInputs`.
#' @return `list(rna, protein)`; each `list(omic, view, features, da, block, manifest_sha256, name_column)`; `da` and
#'   `block` are NULL where the omic's input holds no DA table. Refused (`integration_coregulation_views`) when the import
#'   does not hold both a transcriptomics and a proteomics data set.
#' @noRd
integrationCoregulationLayers <- function(manager) {
    texts <- integrationCoregulationTexts()
    withWorkflowStateScope(manager, function() {
        source <- getWorkflowStateReference(manager, INTEGRATION_INPUTS_STATE)
        object <- readWorkflowExecutionComponents(manager, source, fields = "inputs")
        components <- readWorkflowStateMetadata(manager, source)$data$components
        layer <- function(omic) {
            entry <- object@inputs[[omic]]
            if (is.null(entry) || !length(entry$views)) integrationGuiRefuse(texts[["cor_refusal_views"]], "integration_coregulation_views")
            view <- if (omic %in% entry$views) omic else entry$views[[1L]]
            files <- entry$differential_analysis$files[[view]]
            list(omic = omic, view = view,
                features = as.data.frame(materializeWorkflowTable(manager$.context, components$features[[view]]), stringsAsFactors = FALSE),
                da = if (!is.null(files$table)) as.data.frame(materializeWorkflowTable(manager$.context, files$table),
                    stringsAsFactors = FALSE),
                block = entry$manifest$differential_analysis,
                manifest_sha256 = entry$manifest_sha256, name_column = entry$manifest$source_state$annotation_id_column)
        }
        list(rna = layer("transcriptomics"), protein = layer("proteomics"))
    })
}

# ---------------------------------------------------------------------------------------------------------------
# Comparison matching (D12).
# ---------------------------------------------------------------------------------------------------------------

#' The coefficients of a block's comparison as a named numeric vector.
#' @noRd
integrationCoregulationWeights <- function(comparison) {
    weights <- unlist(comparison$weights)
    if (is.null(weights)) numeric() else weights
}

#' Whether two coefficient vectors are the same comparison: the same group labels (compared exactly) with the same
#' coefficients.
#' @noRd
integrationCoregulationSameWeights <- function(a, b) {
    length(a) == length(b) && setequal(names(a), names(b)) && isTRUE(all.equal(unname(a[sort(names(a))]), unname(b[sort(names(b))]),
        tolerance = 1e-9))
}

#' The comparisons two layers share (D12) and the near misses.
#' @param layers `list(rna, protein)`.
#' @return `list(matches, reversed, rna, protein)`: `matches` a list of `list(rna, protein)` block comparisons; `reversed`
#'   the pairs that are the same groups the other way round; `rna` and `protein` the comparisons' names.
#' @noRd
integrationCoregulationMatches <- function(layers) {
    rna <- layers$rna$block$comparisons
    protein <- layers$protein$block$comparisons
    matches <- list()
    reversed <- list()
    for (a in rna) for (b in protein) {
        wa <- integrationCoregulationWeights(a)
        wb <- integrationCoregulationWeights(b)
        if (integrationCoregulationSameWeights(wa, wb)) {
            matches[[length(matches) + 1L]] <- list(rna = a, protein = b)
        } else if (integrationCoregulationSameWeights(wa, -wb)) {
            reversed[[length(reversed) + 1L]] <- list(rna = a, protein = b)
        }
    }
    list(matches = matches, reversed = reversed, rna = vapply(rna, function(x) as.character(x$name), ""),
        protein = vapply(protein, function(x) as.character(x$name), ""))
}

#' The comparisons the view can show: those that are the same in both omics.
#' @param layers `list(rna, protein)`.
#' @return A data frame: `rna_id`, `protein_id`, `name`, `protein_name`; zero rows when there is none.
#' @noRd
integrationCoregulationComparisons <- function(layers) {
    found <- integrationCoregulationMatches(layers)$matches
    data.frame(rna_id = vapply(found, function(x) as.character(x$rna$id), ""), protein_id = vapply(found, function(x) as.character(x$protein$id), ""),
        name = vapply(found, function(x) as.character(x$rna$name), ""), protein_name = vapply(found, function(x) as.character(x$protein$name), ""),
        stringsAsFactors = FALSE)
}

# ---------------------------------------------------------------------------------------------------------------
# Pairing (D1, D2).
# ---------------------------------------------------------------------------------------------------------------

#' The identity of the inputs a pairing was built from (KIT-436 fold-in): the sha256 of the two feature tables and the RNA's
#' gene-name column, so that a pairing is only used with the layers it was built from.
#' @noRd
integrationCoregulationPairingSignature <- function(rna, protein, name_column = NULL) {
    digest::digest(list(rna = as.data.frame(rna), protein = as.data.frame(protein), name_column = name_column), algo = "sha256")
}

#' The pairing of two layers (KIT-436 fold-in): `integrationCoregulationPairing()` on the layers' feature tables. It does not
#' depend on the comparison, the threshold, the colour limit or the filter, so a caller that recalculates the view on every
#' control change builds it once per import and passes it as `integrationCoregulation(pairing =)`.
#' @param layers `integrationCoregulationLayers()`'s value.
#' @return `integrationCoregulationPairing()`'s value, with its `signature`.
#' @noRd
integrationCoregulationPairingOf <- function(layers) {
    integrationCoregulationPairing(layers$rna$features, layers$protein$features, layers$rna$name_column)
}

#' The tokens of a gene-name text: the parts separated by a space or a colon, the first being the primary name.
#' @noRd
integrationCoregulationTokens <- function(text) {
    if (length(text) != 1L || is.na(text)) return(character())
    parts <- strsplit(text, " |:")[[1L]]
    parts[nzchar(parts)]
}

#' One column of a table as text, or missing values when the column is absent.
#' @noRd
integrationCoregulationColumn <- function(table, name) {
    if (name %in% names(table)) as.character(table[[name]]) else rep(NA_character_, nrow(table))
}

#' Pair the protein groups with the RNA features, one to one (D1, D2). Each protein group reaches RNA features through the
#' first of four key levels at which it reaches any (reference accession; identifier; primary gene name; other names);
#' every protein group and every RNA feature gets one class, and only `paired` goes forward.
#' @param rna,protein The layers' feature tables (`feature_id`, `display_name`, annotation columns).
#' @param name_column The RNA gene-name column (the manifest's `annotation_id_column`), else `display_name`.
#' @return `list(features, pairs)`: `features` one row per feature of both layers (`layer`, `feature_id`, `display_name`,
#'   `class`, `level`, `pair_id`); `pairs` one row per paired gene (`pair_id`, `gene_key`, `level`, `rna_id`, `rna_name`,
#'   `protein_id`, `protein_names`), in gene-key order.
#' @noRd
integrationCoregulationPairing <- function(rna, protein, name_column = NULL) {
    column <- integrationCoregulationColumn
    rna_ids <- as.character(rna$feature_id)
    name_source <- if (is.character(name_column) && length(name_column) == 1L && !is.na(name_column) && name_column %in% names(rna)) name_column else "display_name"
    rna_name <- column(rna, name_source)
    rna_name[!is.na(rna_name) & !nzchar(rna_name)] <- NA_character_
    rna_lower <- tolower(rna_name)
    rna_locus <- column(rna, "locus_tag")
    rna_reference <- column(rna, "reference_accession_used")
    counts <- table(rna_lower[!is.na(rna_lower)])
    unique_name <- !is.na(rna_lower) & rna_lower %in% names(counts)[counts == 1L]
    shared_name <- !is.na(rna_lower) & !unique_name
    protein_ids <- as.character(protein$feature_id)
    n <- length(protein_ids)
    group_names <- column(protein, "group_gene_names")
    first_names <- column(protein, "gene_names")
    protein_reference <- column(protein, "reference_accession_used")
    protein_status <- column(protein, "map_status")
    protein_gene <- column(protein, "reference_gene")
    protein_locus <- column(protein, "locus_tag")
    members <- lapply(strsplit(protein_ids, ";", fixed = TRUE), function(parts) sub("-[0-9]+$", "", trimws(parts)))
    primary <- vector("list", n)
    other <- vector("list", n)
    for (i in seq_len(n)) {
        parts <- if (!is.na(group_names[[i]])) strsplit(paste0(group_names[[i]], ";"), ";", fixed = TRUE)[[1L]] else character()
        if (!length(parts) && !is.na(first_names[[i]])) parts <- first_names[[i]]
        tokens <- lapply(parts, integrationCoregulationTokens)
        first <- unlist(lapply(tokens, function(x) x[seq_len(min(1L, length(x)))]))
        rest <- unlist(lapply(tokens, function(x) if (length(x) > 1L) x[-1L] else character()))
        # A NULL would delete the element: each is a character vector, possibly empty.
        primary[[i]] <- if (is.null(first)) character() else first
        other[[i]] <- if (is.null(rest)) character() else rest
    }
    present <- function(x) x[!is.na(x) & nzchar(x)]
    reach <- vector("list", n)
    level <- rep(NA_integer_, n)
    stopped <- rep(FALSE, n)
    for (i in seq_len(n)) {
        found <- integer()
        if (identical(protein_status[[i]], "mapped") && !is.na(protein_reference[[i]])) {
            found <- which(!is.na(rna_reference) & rna_reference == protein_reference[[i]])
            if (length(found)) level[[i]] <- 1L
        }
        if (!length(found)) {
            keys <- present(c(protein_locus[[i]], members[[i]], primary[[i]]))
            found <- which(rna_ids %in% keys | (!is.na(rna_locus) & rna_locus %in% keys))
            if (length(found)) level[[i]] <- 2L
        }
        if (!length(found)) {
            keys <- tolower(present(c(primary[[i]], protein_gene[[i]])))
            found <- which(unique_name & rna_lower %in% keys)
            if (length(found)) level[[i]] <- 3L else if (any(shared_name & rna_lower %in% keys)) stopped[[i]] <- TRUE
        }
        if (!length(found) && !stopped[[i]]) {
            keys <- present(other[[i]])
            found <- which(rna_ids %in% keys | (!is.na(rna_locus) & rna_locus %in% keys) | (unique_name & rna_lower %in% tolower(keys)))
            if (length(found)) level[[i]] <- 4L
        }
        reach[[i]] <- found
    }
    reached <- tabulate(as.integer(unlist(reach)), nbins = length(rna_ids))
    size <- lengths(reach)
    group_class <- rep(NA_character_, n)
    for (i in seq_len(n)) {
        group_class[[i]] <- if (identical(protein_status[[i]], "ambiguous_group")) {
            "several_genes"
        } else if (size[[i]] >= 2L) {
            if (identical(level[[i]], 4L)) "name_ambiguous" else "several_genes"
        } else if (size[[i]] == 1L) {
            if (reached[[reach[[i]]]] >= 2L) "several_protein_groups" else "paired"
        } else if (stopped[[i]]) {
            "rna_name_not_unique"
        } else if (!length(present(c(primary[[i]], other[[i]], protein_gene[[i]], protein_reference[[i]])))) {
            "no_key"
        } else {
            "protein_only_measured"
        }
    }
    rna_class <- rep("rna_only_measured", length(rna_ids))
    rna_class[shared_name] <- "rna_name_not_unique"
    reacher <- rep(NA_integer_, length(rna_ids))
    for (i in seq_len(n)) if (size[[i]] >= 1L) reacher[reach[[i]]] <- i
    for (j in which(reached >= 1L)) {
        rna_class[[j]] <- if (reached[[j]] >= 2L) "several_protein_groups" else group_class[[reacher[[j]]]]
    }
    rna_level <- rep(NA_integer_, length(rna_ids))
    for (j in which(reached == 1L)) rna_level[[j]] <- level[[reacher[[j]]]]
    paired <- which(group_class == "paired")
    rna_of <- vapply(paired, function(i) reach[[i]], integer(1))
    gene_key <- ifelse(is.na(rna_name[rna_of]), rna_ids[rna_of], rna_name[rna_of])
    ordered <- order(gene_key, rna_ids[rna_of], method = "radix")
    paired <- paired[ordered]
    rna_of <- rna_of[ordered]
    gene_key <- gene_key[ordered]
    pair_id <- if (length(paired)) sprintf("pair_%04d", seq_along(paired)) else character()
    levels <- INTEGRATION_COREGULATION_LEVELS
    pairs <- data.frame(pair_id = pair_id, gene_key = gene_key, level = levels[level[paired]], rna_id = rna_ids[rna_of],
        rna_name = rna_name[rna_of], protein_id = protein_ids[paired], protein_names = ifelse(is.na(group_names[paired]),
            first_names[paired], group_names[paired]), stringsAsFactors = FALSE)
    rna_pair <- rep(NA_character_, length(rna_ids))
    rna_pair[rna_of] <- pair_id
    protein_pair <- rep(NA_character_, n)
    protein_pair[paired] <- pair_id
    display <- function(table) if ("display_name" %in% names(table)) as.character(table$display_name) else as.character(table$feature_id)
    features <- rbind(
        data.frame(layer = rep("rna", length(rna_ids)), feature_id = rna_ids, display_name = display(rna), class = rna_class,
            level = levels[rna_level], pair_id = rna_pair, stringsAsFactors = FALSE),
        data.frame(layer = rep("protein", n), feature_id = protein_ids, display_name = display(protein), class = group_class,
            level = levels[level], pair_id = protein_pair, stringsAsFactors = FALSE))
    rownames(features) <- NULL
    list(features = features, pairs = pairs, signature = integrationCoregulationPairingSignature(rna, protein, name_column))
}

# ---------------------------------------------------------------------------------------------------------------
# Statistics (D10), colour limit (D7).
# ---------------------------------------------------------------------------------------------------------------

#' Direction agreement among genes called in both layers (D10 item 3): observed agreement, the agreement expected if the
#' two directions were independent given their shares, and Cohen's kappa; with fewer than `INTEGRATION_COREGULATION_MIN_AGREEMENT`
#' genes the counts only.
#' @param n_uu,n_dd,n_ud,n_du Both higher, both lower, RNA higher and protein lower, RNA lower and protein higher.
#' @return `list(n, n_uu, n_dd, n_ud, n_du, c_obs, p_r, p_p, c_exp, kappa, status)`; `status` is `ok`, `counts_only` (n below
#'   the bound; the rates are missing) or `kappa_not_defined` (C_exp = 1; kappa missing).
#' @noRd
integrationCoregulationAgreement <- function(n_uu, n_dd, n_ud, n_du) {
    n <- n_uu + n_dd + n_ud + n_du
    out <- list(n = n, n_uu = n_uu, n_dd = n_dd, n_ud = n_ud, n_du = n_du, c_obs = NA_real_, p_r = NA_real_, p_p = NA_real_,
        c_exp = NA_real_, kappa = NA_real_, status = "counts_only")
    if (n < INTEGRATION_COREGULATION_MIN_AGREEMENT) return(out)
    out$c_obs <- (n_uu + n_dd) / n
    out$p_r <- (n_uu + n_ud) / n
    out$p_p <- (n_uu + n_du) / n
    out$c_exp <- out$p_r * out$p_p + (1 - out$p_r) * (1 - out$p_p)
    out$status <- "ok"
    if (isTRUE(all.equal(out$c_exp, 1, tolerance = 1e-12))) {
        out$status <- "kappa_not_defined"
    } else {
        out$kappa <- (out$c_obs - out$c_exp) / (1 - out$c_exp)
    }
    out
}

#' The colour limit (D7): the 98th percentile (type 7) of the absolute log2 fold changes pooled over both layers of the
#' tested pairs, rounded up to a multiple of 0.5, at least 1.
#' @param values The pooled log2 fold changes.
#' @noRd
integrationCoregulationColourLimit <- function(values) {
    values <- abs(values[is.finite(values)])
    if (!length(values)) return(1)
    max(1, ceiling(round(unname(stats::quantile(values, 0.98, type = 7)) / 0.5, 10)) * 0.5)
}

#' The order within each cell (D9): both-called cells by decreasing min(|RNA|, |protein|) fold change, cells where one layer
#' is called by decreasing |fold change| of the called layer, the centre by decreasing max; ties by gene key.
#' @param pairs The tested pairs' rows with `rna_state`, `protein_state`, `rna_log2fc`, `protein_log2fc`, `gene_key`.
#' @return The rank within the pair's cell (integer), in the rows' order.
#' @noRd
integrationCoregulationRank <- function(pairs) {
    r <- abs(pairs$rna_log2fc)
    p <- abs(pairs$protein_log2fc)
    both <- pairs$rna_state != "none" & pairs$protein_state != "none"
    rna_only <- pairs$rna_state != "none" & pairs$protein_state == "none"
    protein_only <- pairs$rna_state == "none" & pairs$protein_state != "none"
    score <- ifelse(both, pmin(r, p), ifelse(rna_only, r, ifelse(protein_only, p, pmax(r, p))))
    rank <- rep(NA_integer_, nrow(pairs))
    for (cell in unique(pairs$cell)) {
        at <- which(pairs$cell == cell)
        rank[at[order(-score[at], pairs$gene_key[at], method = "radix")]] <- seq_along(at)
    }
    rank
}

#' The correlations and the agreement of one set of tested pairs (D10 items 2 to 4).
#' @param pairs The tested pairs' rows.
#' @return `list(n, pearson, spearman, agreement, sign_agreement)`.
#' @noRd
integrationCoregulationSummary <- function(pairs) {
    n <- nrow(pairs)
    correlation <- function(method) if (n < 3L) NA_real_ else suppressWarnings(stats::cor(pairs$rna_log2fc, pairs$protein_log2fc,
        method = method))
    both <- pairs$rna_state != "none" & pairs$protein_state != "none"
    count <- function(rna, protein) sum(both & pairs$rna_state == rna & pairs$protein_state == protein)
    agreement <- integrationCoregulationAgreement(count("up", "up"), count("down", "down"), count("up", "down"), count("down", "up"))
    # The sign of the estimates over every tested pair with a non-zero value in both layers.
    nonzero <- which(pairs$rna_log2fc != 0 & pairs$protein_log2fc != 0)
    sr <- pairs$rna_log2fc[nonzero] > 0
    sp <- pairs$protein_log2fc[nonzero] > 0
    sign_agreement <- integrationCoregulationAgreement(sum(sr & sp), sum(!sr & !sp), sum(sr & !sp), sum(!sr & sp))
    list(n = n, pearson = correlation("pearson"), spearman = correlation("spearman"), agreement = agreement,
        sign_agreement = sign_agreement)
}

# ---------------------------------------------------------------------------------------------------------------
# The entry function.
# ---------------------------------------------------------------------------------------------------------------

#' One layer's DA rows of one comparison, in the shape the pairs use.
#' @noRd
integrationCoregulationLayerTable <- function(layer, comparison_id) {
    da <- layer$da
    rows <- da[da$comparison == comparison_id, , drop = FALSE]
    data.frame(feature_id = as.character(rows$feature_id), log2fc = as.numeric(rows$log2fc), p = as.numeric(rows$p_value),
        padj = as.numeric(rows$p_adjusted_bh), stringsAsFactors = FALSE)
}

#' The co- and anti-regulation view's data for one comparison (D1 to D12).
#' @param layers `integrationCoregulationLayers()`'s value, or the same list built from plain tables.
#' @param comparison NULL (the first comparison both omics share), or one of the shared comparisons' ids or names.
#' @param alpha NULL (the DAs' threshold when they are equal, else 0.05) or the threshold of the call (D4).
#' @param colour_limit NULL (D7's rule) or the limit to use.
#' @param model NULL, or `integrationCoregulationModel()`'s value: `list(current, weights)`, `weights` a named list by data
#'   set of the model's weight tables (`feature_id`, then one column per factor, as `integrationModelViewTable()` reads them).
#' @param factor,top_n The factor of the filter (D11) and the number of top-weighted features per data set. The filter is
#'   available only for a current model that holds both data sets and the factor in both (`filter$available`, with
#'   `filter$reason` when not); it is active when it is available and a factor is given.
#' @param pairing NULL (the pairing is built here, as `integrationCoregulationPairingOf(layers)`), or that function's value for
#'   these layers, built once and reused; one built from other feature tables or another gene-name column is refused
#'   (`integration_coregulation_pairing`), never used.
#' @return `list(features, pairs, counts, summary, notices, settings)` (KIT-436 section 6; `counts$one_layer` holds, per
#'   layer, the features measured in that layer only as `n`, `up`, `down`, `none`, `not_tested`), or a classed refusal
#'   (`integration_coregulation_views`, `_no_da`, `_no_comparison`, `_not_tested`, `_too_few_pairs`, `_settings`, `_pairing`; each also
#'   `integration_refused`).
#' @noRd
integrationCoregulation <- function(layers, comparison = NULL, alpha = NULL, colour_limit = NULL, model = NULL, factor = NULL,
    top_n = INTEGRATION_COREGULATION_TOP_N, pairing = NULL) {
    texts <- integrationCoregulationTexts()
    refuse <- function(text, class) integrationGuiRefuse(text, paste0("integration_coregulation_", class))
    if (is.null(layers$rna) || is.null(layers$protein)) refuse(texts[["cor_refusal_views"]], "views")
    for (key in c("rna", "protein")) {
        layer <- layers[[key]]
        if (is.null(layer$da) || is.null(layer$block) || !identical(layer$block$status, "current")) {
            omic <- if (identical(key, "rna")) "transcriptomics" else "proteomics"
            status <- layer$block$status %||% "not recorded"
            reason <- layer$block$reason %||% "the input records no reason"
            refuse(if (identical(status, "unavailable")) sprintf(texts[["cor_refusal_no_da_unavailable"]], omic, reason) else
                sprintf(texts[["cor_refusal_no_da"]], omic, status, reason), "no_da")
        }
    }
    if (!is.null(alpha) && !(is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) && alpha > 0 && alpha < 1)) {
        refuse(texts[["cor_refusal_settings"]], "settings")
    }
    if (!is.null(colour_limit) && !(is.numeric(colour_limit) && length(colour_limit) == 1L && is.finite(colour_limit) && colour_limit > 0)) {
        refuse(texts[["cor_refusal_settings"]], "settings")
    }
    found <- integrationCoregulationMatches(layers)
    if (!length(found$matches)) {
        near <- vapply(found$reversed, function(x) sprintf(texts[["cor_refusal_reversed"]], x$rna$name, x$protein$name), "")
        refuse(paste(c(sprintf(texts[["cor_refusal_no_comparison"]], paste(found$rna, collapse = "; "), paste(found$protein, collapse = "; ")),
            near), collapse = " "), "no_comparison")
    }
    chosen <- found$matches[[1L]]
    if (!is.null(comparison)) {
        hit <- Filter(function(x) comparison %in% c(x$rna$id, x$protein$id, x$rna$name, x$protein$name), found$matches)
        if (!length(hit)) refuse(sprintf(texts[["cor_refusal_unknown_comparison"]], comparison), "no_comparison")
        chosen <- hit[[1L]]
    }
    tables <- list(rna = integrationCoregulationLayerTable(layers$rna, chosen$rna$id),
        protein = integrationCoregulationLayerTable(layers$protein, chosen$protein$id))
    for (key in c("rna", "protein")) {
        if (!any(!is.na(tables[[key]]$padj))) refuse(sprintf(texts[["cor_refusal_not_tested"]], if (identical(key, "rna")) "RNA" else "protein"),
            "not_tested")
    }
    if (is.null(pairing)) {
        paired <- integrationCoregulationPairingOf(layers)
    } else {
        current <- integrationCoregulationPairingSignature(layers$rna$features, layers$protein$features, layers$rna$name_column)
        if (!is.list(pairing) || !identical(pairing$signature, current)) refuse(texts[["cor_refusal_pairing"]], "pairing")
        paired <- pairing
    }
    thresholds <- c(rna = as.numeric(layers$rna$block$model$threshold %||% NA_real_), protein = as.numeric(layers$protein$block$model$threshold %||% NA_real_))
    alpha_source <- if (is.null(alpha)) "default" else "user"
    if (is.null(alpha)) alpha <- if (all(is.finite(thresholds)) && thresholds[["rna"]] == thresholds[["protein"]]) thresholds[["rna"]] else 0.05
    pairs <- paired$pairs
    at_rna <- match(pairs$rna_id, tables$rna$feature_id)
    at_protein <- match(pairs$protein_id, tables$protein$feature_id)
    for (key in c("rna", "protein")) {
        at <- if (identical(key, "rna")) at_rna else at_protein
        table <- tables[[key]]
        pairs[[paste0(key, "_log2fc")]] <- table$log2fc[at]
        pairs[[paste0(key, "_p")]] <- table$p[at]
        pairs[[paste0(key, "_padj")]] <- table$padj[at]
        pairs[[paste0(key, "_tested")]] <- !is.na(table$padj[at])
        pairs[[paste0(key, "_called")]] <- !is.na(table$padj[at]) & table$padj[at] < alpha
        fc <- table$log2fc[at]
        pairs[[paste0(key, "_direction")]] <- ifelse(pairs[[paste0(key, "_called")]] & !is.na(fc) & fc > 0, "up",
            ifelse(pairs[[paste0(key, "_called")]] & !is.na(fc) & fc < 0, "down", NA_character_))
        pairs[[paste0(key, "_state")]] <- ifelse(is.na(pairs[[paste0(key, "_direction")]]), "none", pairs[[paste0(key, "_direction")]])
    }
    pairs$tested <- pairs$rna_tested & pairs$protein_tested
    n_tested <- sum(pairs$tested)
    if (n_tested < INTEGRATION_COREGULATION_MIN_PAIRS) {
        refuse(sprintf(texts[["cor_refusal_too_few"]], n_tested, INTEGRATION_COREGULATION_MIN_PAIRS), "too_few_pairs")
    }
    tested <- pairs[pairs$tested, , drop = FALSE]
    limit_source <- if (is.null(colour_limit)) "default" else "user"
    limit <- if (is.null(colour_limit)) integrationCoregulationColourLimit(c(tested$rna_log2fc, tested$protein_log2fc)) else colour_limit
    cells <- integrationCoregulationCells()
    pairs$cell <- NA_character_
    pairs$rank <- NA_integer_
    pairs$cell[pairs$tested] <- sprintf("rna_%s_protein_%s", tested$rna_state, tested$protein_state)
    tested$cell <- pairs$cell[pairs$tested]
    pairs$rank[pairs$tested] <- integrationCoregulationRank(tested)
    pairs$rna_clamped <- pairs$tested & abs(pairs$rna_log2fc) > limit
    pairs$protein_clamped <- pairs$tested & abs(pairs$protein_log2fc) > limit
    zero_called <- c(rna = sum(pairs$tested & pairs$rna_called & pairs$rna_log2fc == 0, na.rm = TRUE),
        protein = sum(pairs$tested & pairs$protein_called & pairs$protein_log2fc == 0, na.rm = TRUE))
    # The factor filter (D11): available only for a model trained on the current import that holds both data sets and the
    # factor in both; `filter$reason` says why not.
    filter <- list(available = FALSE, reason = NULL, factor = factor, top_n = as.integer(top_n), active = FALSE)
    pairs$rna_weight <- NA_real_
    pairs$protein_weight <- NA_real_
    pairs$kept <- TRUE
    if (is.null(model)) {
        filter$reason <- texts[["cor_filter_no_model"]]
    } else if (!isTRUE(model$current)) {
        filter$reason <- texts[["cor_filter_stale"]]
    } else {
        views <- c(layers$rna$view, layers$protein$view)
        absent <- views[!vapply(views, function(view) is.data.frame(model$weights[[view]]), logical(1))]
        if (length(absent)) {
            filter$reason <- sprintf(texts[["cor_filter_missing_view"]], paste(absent, collapse = ", "))
        } else {
            filter$available <- TRUE
        }
    }
    if (filter$available && !is.null(factor)) {
        weights <- function(layer) {
            table <- model$weights[[layer$view]]
            if (!factor %in% names(table)) return(NULL)
            stats::setNames(as.numeric(table[[factor]]), as.character(table$feature_id))
        }
        w_rna <- weights(layers$rna)
        w_protein <- weights(layers$protein)
        missing_factor <- c(if (is.null(w_rna)) layers$rna$view, if (is.null(w_protein)) layers$protein$view)
        if (length(missing_factor)) {
            filter$available <- FALSE
            filter$reason <- sprintf(texts[["cor_filter_no_factor"]], factor, paste(missing_factor, collapse = ", "))
        } else {
            top <- function(w) names(sort(abs(w), decreasing = TRUE, method = "radix"))[seq_len(min(top_n, length(w)))]
            pairs$rna_weight <- unname(w_rna[pairs$rna_id])
            pairs$protein_weight <- unname(w_protein[pairs$protein_id])
            pairs$kept <- pairs$rna_id %in% top(w_rna) | pairs$protein_id %in% top(w_protein)
            filter$active <- TRUE
        }
    }
    # What each layer's DA used, for the notices and the settings.
    model_of <- function(layer) layer$block$model
    layer_settings <- lapply(list(rna = layers$rna, protein = layers$protein), function(layer) list(omic = layer$omic, view = layer$view,
        model = model_of(layer), tau = as.numeric(model_of(layer)$treat_lfc %||% 0), threshold = as.numeric(model_of(layer)$threshold %||% NA_real_),
        significance_method = model_of(layer)$significance_method, manifest_sha256 = layer$manifest_sha256))
    notices <- list()
    note <- function(id, text) notices[[length(notices) + 1L]] <<- list(id = id, text = text)
    fmt <- function(x) format(x, digits = 6, trim = TRUE)
    for (key in c("rna", "protein")) {
        if (is.finite(thresholds[[key]]) && thresholds[[key]] != alpha) {
            note("alpha", sprintf(texts[["cor_notice_alpha"]], if (identical(key, "rna")) "RNA" else "protein", fmt(thresholds[[key]]), fmt(alpha)))
        }
        if (identical(layer_settings[[key]]$significance_method, "storey")) {
            note("storey", sprintf(texts[["cor_notice_storey"]], if (identical(key, "rna")) "RNA" else "protein"))
        }
    }
    if (!identical(layer_settings$rna$tau, layer_settings$protein$tau)) {
        note("tau", sprintf(texts[["cor_notice_tau"]], fmt(layer_settings$rna$tau), fmt(layer_settings$protein$tau)))
    }
    different <- function(field) !identical(as.character(model_of(layers$rna)[[field]]), as.character(model_of(layers$protein)[[field]]))
    if (different("model")) note("test", sprintf(texts[["cor_notice_test"]], model_of(layers$rna)$model, model_of(layers$protein)$model))
    if (different("formula")) note("formula", sprintf(texts[["cor_notice_formula"]], model_of(layers$rna)$formula, model_of(layers$protein)$formula))
    sizes <- function(x) paste(names(unlist(x$groups_n)), unlist(x$groups_n), sep = " = ", collapse = ", ")
    if (!identical(sizes(chosen$rna)[[1L]], sizes(chosen$protein)[[1L]])) {
        note("group_sizes", sprintf(texts[["cor_notice_group_sizes"]], sizes(chosen$rna), sizes(chosen$protein)))
    }
    tested_set <- pairs[pairs$tested, , drop = FALSE]
    counts_of <- function(set) {
        by_cell <- vapply(cells$cell, function(cell) sum(set$cell == cell, na.rm = TRUE), integer(1))
        list(cells = by_cell, pairs = nrow(set), clamped = c(rna = sum(set$rna_clamped), protein = sum(set$protein_clamped)))
    }
    class_counts <- stats::aggregate(feature_id ~ layer + class, data = paired$features, FUN = length)
    names(class_counts)[names(class_counts) == "feature_id"] <- "n"
    full <- merge(expand.grid(layer = c("rna", "protein"), class = INTEGRATION_COREGULATION_CLASSES, stringsAsFactors = FALSE), class_counts,
        by = c("layer", "class"), all.x = TRUE)
    full$n[is.na(full$n)] <- 0L
    full <- full[order(full$layer, match(full$class, INTEGRATION_COREGULATION_CLASSES), method = "radix"), , drop = FALSE]
    rownames(full) <- NULL
    # D3: per layer, the features measured in that layer only, by what the layer's own DA says of them (same alpha and rule).
    features <- paired$features
    for (column in c("log2fc", "padj")) features[[column]] <- NA_real_
    for (key in c("rna", "protein")) {
        rows <- features$layer == key
        at <- match(features$feature_id[rows], tables[[key]]$feature_id)
        features$log2fc[rows] <- tables[[key]]$log2fc[at]
        features$padj[rows] <- tables[[key]]$padj[at]
    }
    features$tested <- !is.na(features$padj)
    features$called <- features$tested & features$padj < alpha
    features$direction <- ifelse(features$called & !is.na(features$log2fc) & features$log2fc > 0, "up",
        ifelse(features$called & !is.na(features$log2fc) & features$log2fc < 0, "down", NA_character_))
    one_layer <- lapply(stats::setNames(c("rna", "protein"), c("rna", "protein")), function(key) {
        only <- features[features$layer == key & features$class == paste0(key, "_only_measured"), , drop = FALSE]
        up <- sum(only$direction %in% "up")
        down <- sum(only$direction %in% "down")
        c(n = nrow(only), up = up, down = down, none = sum(only$tested) - up - down, not_tested = sum(!only$tested))
    })
    counts <- c(counts_of(tested_set), list(classes = full, not_tested = c(rna = sum(!pairs$rna_tested), protein = sum(!pairs$protein_tested)),
        zero_fc_called = zero_called, one_layer = one_layer))
    summary <- integrationCoregulationSummary(tested_set)
    if (isTRUE(filter$active)) {
        kept <- tested_set[tested_set$kept, , drop = FALSE]
        counts$subset <- counts_of(kept)
        summary$subset <- integrationCoregulationSummary(kept)
        both <- !is.na(kept$rna_weight) & !is.na(kept$protein_weight)
        summary$subset$weight_sign <- list(n = sum(both), same = sum(both & sign(kept$rna_weight) == sign(kept$protein_weight)))
    }
    pairs <- pairs[order(pairs$pair_id, method = "radix"), , drop = FALSE]
    rownames(pairs) <- NULL
    positive <- names(integrationCoregulationWeights(chosen$rna))[integrationCoregulationWeights(chosen$rna) > 0]
    negative <- names(integrationCoregulationWeights(chosen$rna))[integrationCoregulationWeights(chosen$rna) < 0]
    settings <- list(comparison = list(rna_id = chosen$rna$id, protein_id = chosen$protein$id, name = chosen$rna$name,
        protein_name = chosen$protein$name, expression = chosen$rna$expression, weights = integrationCoregulationWeights(chosen$rna),
        higher_in = positive, than = negative), alpha = alpha, alpha_source = alpha_source, colour_limit = limit,
        colour_limit_source = limit_source, filter = filter, layers = layer_settings, tested_pairs = n_tested,
        package_version = as.character(utils::packageVersion("MultiScholaR")))
    list(features = features, pairs = pairs, counts = counts, summary = summary, notices = notices, settings = settings)
}

#' A model product's weights for the factor filter (D11; KIT-436): each data set's weight table read with
#' `integrationModelViewTable()` (one data set at a time), and whether the model was trained on the current import.
#' @param manager The owner of the store that holds the model.
#' @param product The model product (v2), or NULL for no model.
#' @param current TRUE when the model was trained on the current import (the caller's own check, as for the Results tab).
#' @return NULL, or `list(current, weights)` for `integrationCoregulation(model =)`.
#' @noRd
integrationCoregulationModel <- function(manager, product, current = FALSE) {
    if (is.null(product)) return(NULL)
    weights <- lapply(stats::setNames(names(product$weights), names(product$weights)),
        function(view) integrationModelViewTable(manager, product, "weights", view))
    list(current = isTRUE(current), weights = weights)
}

#' The summary's sentences with their numbers (D10; DRAFT strings): the caption, the counts and the agreement.
#' @param result `integrationCoregulation()`'s value.
#' @param texts The strings.
#' @return A named character vector (`caption`, `correlation`, `agreement_counts`, `agreement`, `sign`; with the
#'   filter active also `subset`, `weight_sign` and `filter_limit`).
#' @noRd
integrationCoregulationSentences <- function(result, texts = integrationCoregulationTexts()) {
    number <- function(x, digits = 3L) if (is.na(x)) texts[["cor_not_defined"]] else formatC(x, digits = digits, format = "f")
    percent <- function(x) if (is.na(x)) texts[["cor_not_defined"]] else sprintf("%.1f%%", 100 * x)
    s <- result$summary
    a <- s$agreement
    sign <- s$sign_agreement
    out <- c(caption = sprintf(texts[["cor_caption_direction"]], paste(result$settings$comparison$higher_in, collapse = " and "),
        paste(result$settings$comparison$than, collapse = " and ")),
        correlation = sprintf(texts[["cor_summary_correlation"]], s$n, number(s$pearson), number(s$spearman)),
        agreement_counts = sprintf(texts[["cor_summary_agreement_counts"]], a$n, a$n_uu, a$n_dd, a$n_ud, a$n_du),
        agreement = if (identical(a$status, "counts_only")) texts[["cor_summary_agreement_few"]] else
            sprintf(texts[["cor_summary_agreement"]], percent(a$c_obs), percent(a$c_exp), number(a$kappa)),
        sign = if (identical(sign$status, "counts_only")) texts[["cor_summary_sign_few"]] else
            sprintf(texts[["cor_summary_sign"]], sign$n, percent(sign$c_obs), percent(sign$c_exp)))
    filter <- result$settings$filter
    if (isTRUE(filter$active)) {
        out <- c(out, subset = sprintf(texts[["cor_filter_subset"]], filter$factor, filter$top_n),
            weight_sign = sprintf(texts[["cor_summary_weight_sign"]], s$subset$weight_sign$n, s$subset$weight_sign$same),
            filter_limit = texts[["cor_caveat_filter_selection"]])
    }
    out
}
