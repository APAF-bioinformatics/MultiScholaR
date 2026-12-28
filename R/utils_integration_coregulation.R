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
        # %s: the omic, twice.
        cor_refusal_omic = "The import holds no %s data set, which this view needs. Save the %s Summary tab for integration, then import again.",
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
        # DRAFT WORDING (VAL-1206) the label of the whole-set statistics in a filtered export's legend.
        cor_legend_all_pairs = "All tested pairs (the figure does not draw all of them; the subset below is drawn):",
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
        cor_refusal_too_few = "Only %d genes are paired and tested in both layers; at least %d are needed.",
        # KIT-439, DRAFT WORDING FOR THE OWNER (WORDING-093 rows K439-*): the static export. %d: genes in the cell.
        cor_fig_count = "n = %d",
        # %d: genes in the cell that are in the table and not drawn.
        cor_fig_more = "+ %d more not drawn",
        # %d: genes called in neither layer.
        cor_fig_centre = "%d genes: called in neither layer, not drawn",
        # The two axes of the grid (one label each, an arrow towards "higher").
        cor_fig_axis_rna = "RNA: lower, no evidence of change, higher",
        cor_fig_axis_protein = "Protein: lower, no evidence of change, higher",
        cor_fig_bar_title = "log2 fold change (one scale for RNA and protein)",
        # %s: the colour limit.
        cor_fig_bar_low = "-%s or lower",
        cor_fig_bar_high = "%s or higher",
        # %s: the adjusted p-value threshold.
        cor_fig_key_called = "Circle: adjusted p below %s",
        # %s: the words for no evidence of change (with the fold-change threshold when it is above 0).
        cor_fig_key_not = "Square: %s",
        # %s: the RNA threshold, the protein threshold.
        cor_fig_tau_both = "%s in RNA, %s in protein",
        cor_fig_key_top = "Top: RNA",
        cor_fig_key_bottom = "Bottom: protein",
        cor_fig_preset_single = "single column (84 x 120 mm)",
        cor_fig_preset_double = "double column (177 x 150 mm)",
        cor_fig_format_pdf = "pdf, fonts embedded",
        cor_fig_format_png = "png, 600 dpi",
        # %s: the folder of the figure and its legend, the folder of the tables.
        cor_fig_saved = "Saved the figure and its legend in %s and the tables in %s.",
        cor_fig_refusal_cairo = paste("The figure cannot be saved as a pdf with its fonts embedded because this R has no Cairo",
            "graphics. Save it as a png instead."),
        cor_fig_refusal_option = paste("The figure size must be single or double, the gene names must be gene or none, and the",
            "file must be a pdf or a png."),
        cor_fig_refusal_result = "There is no co- and anti-regulation result to save.",
        cor_fig_refusal_model = paste("The figure shows the subset chosen by a trained model, so it cannot be saved without saying which",
            "model that is."),
        cor_fig_legend_title = "Legend for the figure of co- and anti-regulation of transcripts and proteins.",
        # %s: the adjusted p-value threshold, the words for no evidence of change.
        cor_fig_legend_glyph = paste("Each gene is two stacked symbols: the upper one is the transcript (RNA) and the lower one the",
            "protein. A circle means the adjusted p-value of that layer is below %s; a square means %s. The fill is the log2 fold",
            "change, on one colour scale for both layers."),
        cor_fig_legend_grid = paste("The nine cells follow what each layer shows: the columns are the RNA (lower, no evidence of",
            "change, higher) and the rows the protein (higher, no evidence of change, lower). Within a cell the genes are ordered by",
            "the size of the change. The centre cell is shown as its count."),
        # %s: the figure size, the file format.
        cor_fig_legend_size = "Figure size: %s; file: %s.",
        # %d: genes in the figure's cells but not drawn, of them in the centre cell, beyond the capacity of a cell.
        cor_fig_legend_drawn = "Genes in the tables and not drawn: %d (%d in the centre cell, %d beyond the capacity of a cell).",
        # %d: genes drawn without a name (B).
        cor_fig_legend_ranked = paste("In a cell with more genes than fit with their names, the genes with the largest change (the order",
            "of the cells above) are named and the next ones are drawn without a name. Genes drawn without a name: %d."),
        # %d: pages of the supplementary pdf; %s: its file.
        cor_fig_legend_supplement = paste("The supplementary pdf %2$s draws the genes of the eight cells outside the centre (only the genes",
            "kept by the filter when the filter is on) in %1$d pages; the genes of the centre cell are in the tables only."),
        # %d: the first and the last gene drawn on this page of a cell, the genes of the cell.
        cor_fig_range = "Genes %d to %d of %d",
        cor_fig_all_shown = "All shown",
        # %d: this page, the pages.
        cor_fig_page = "Page %d of %d",
        # %s: the gene name.
        cor_fig_refusal_supplement_wide = paste("The gene name %s is wider than a cell at this figure size, so the supplementary pdf cannot",
            "place it. Use the double-column size."),
        # %d: the most pages.
        cor_fig_refusal_supplement_cap = "The supplementary pdf would need more than %d pages, so it was not made.",
        cor_fig_refusal_supplement_cairo = "The supplementary pdf needs Cairo graphics, which this R does not have."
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
            view <- if (omic %in% entry$views) omic else entry$views[[1L]]
            files <- entry$differential_analysis$files[[view]]
            list(omic = omic, view = view,
                features = as.data.frame(materializeWorkflowTable(manager$.context, components$features[[view]]), stringsAsFactors = FALSE),
                da = if (!is.null(files$table)) as.data.frame(materializeWorkflowTable(manager$.context, files$table),
                    stringsAsFactors = FALSE),
                block = entry$manifest$differential_analysis,
                manifest_sha256 = entry$manifest_sha256, name_column = entry$manifest$source_state$annotation_id_column)
        }
        missing <- Filter(function(omic) !length(object@inputs[[omic]]$views), c("transcriptomics", "proteomics"))
        if (length(missing)) integrationGuiRefuse(paste(sprintf(texts[["cor_refusal_omic"]], missing, missing), collapse = " "),
            "integration_coregulation_views")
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
    no_da <- character()
    for (key in c("rna", "protein")) {
        layer <- layers[[key]]
        if (is.null(layer$da) || is.null(layer$block) || !identical(layer$block$status, "current")) {
            omic <- if (identical(key, "rna")) "transcriptomics" else "proteomics"
            status <- layer$block$status %||% "not recorded"
            reason <- layer$block$reason %||% "the input records no reason"
            no_da <- c(no_da, if (identical(status, "unavailable")) sprintf(texts[["cor_refusal_no_da_unavailable"]], omic, reason) else
                sprintf(texts[["cor_refusal_no_da"]], omic, status, reason))
        }
    }
    if (length(no_da)) refuse(paste(no_da, collapse = " "), "no_da")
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

# ---------------------------------------------------------------------------------------------------------------
# KIT-439: the static, publication-quality export (stage D): the figure, its capacity and size rules, its writer and the
# save through the publication path. It draws and writes what `integrationCoregulation()` returned and computes no statistic.
# ---------------------------------------------------------------------------------------------------------------

# Page presets in mm (KIT-439 section 2, VAL-1022; within the ACS limits for the Journal of Proteome Research): width, height and
# the height of the legend block at the foot of the page.
INTEGRATION_COREGULATION_PRESETS <- list(single = c(width = 84, height = 120, legend = 28), double = c(width = 177, height = 150, legend = 20))
# Geometry in mm: the page margin, the strip of the y axis (left), the band of the x axis (bottom), a cell's header (two text lines) and pad, a
# glyph's cell side (a glyph is two stacked cells), the gaps between glyphs and between glyph rows (KIT-436 D9), a label line.
INTEGRATION_COREGULATION_GEOMETRY <- c(margin = 1.5, row_strip = 7, axis_band = 7, cell_header = 5, cell_pad = 0.8, glyph = 2.2,
    gap_x = 0.6, gap_y = 1, label_height = 2.4)
# One minimum text size for every text (pt); lines in ggplot2's linewidth (mm; times `.pt` times 0.75 is points); the outline of a glyph.
INTEGRATION_COREGULATION_TEXT_PT <- 6
INTEGRATION_COREGULATION_LINE_MM <- 0.35
INTEGRATION_COREGULATION_STROKE <- 0.4
INTEGRATION_COREGULATION_DPI <- 600
# The Cairo package's pdf device emulates X11 and draws 0.5 pt larger text, a circle 1 pt wider (radius + 0.5) and a line width of
# `lwd` points where R's devices draw 1/96 inch (x 0.75): a pdf is laid out with these offsets taken off, so that it is drawn at the
# geometry of the layout (KIT-439 owner-revision audit, O439-01).
INTEGRATION_COREGULATION_PDF_TEXT_OFFSET <- 0.5
INTEGRATION_COREGULATION_PDF_LINE_SCALE <- 0.75
# B (VAL-1052/VAL-1062): the minimum share of a crowded cell's labelled rows that keeps its names; C: the most pages of the supplement.
INTEGRATION_COREGULATION_LABEL_SHARE <- 0.5
INTEGRATION_COREGULATION_SUPPLEMENT_MAX_PAGES <- 300L
INTEGRATION_COREGULATION_LABEL <- "integration-coregulation"
INTEGRATION_COREGULATION_CAVEATS <- c("cor_caveat_fdr", "cor_caveat_independence", "cor_caveat_shared_samples", "cor_caveat_attenuation",
    "cor_caveat_selection", "cor_caveat_not_random", "cor_caveat_power", "cor_caveat_mechanism")

#' Refuse a figure size, gene-label setting or file format that is not one of the offered ones.
#' @noRd
integrationCoregulationCheckOptions <- function(preset, labels, format = "png", texts = integrationCoregulationTexts()) {
    one <- function(x, values) is.character(x) && length(x) == 1L && !is.na(x) && x %in% values
    if (!(one(preset, names(INTEGRATION_COREGULATION_PRESETS)) && one(labels, c("gene", "none")) && one(format, c("pdf", "png")))) {
        integrationGuiRefuse(texts[["cor_fig_refusal_option"]], "integration_coregulation_export")
    }
    invisible(TRUE)
}

#' The width in mm of texts at the minimum size in the font of the device that writes the file (a temporary `Cairo::CairoPDF` for a pdf, a
#' Cairo png at 600 dpi for a png; `pdf` where there is no Cairo), plus 5 percent.
#' @param labels The texts.
#' @return Widths in mm, in the order of `labels`.
#' @noRd
integrationCoregulationTextWidth <- function(labels, size = INTEGRATION_COREGULATION_TEXT_PT, family = "sans", cairo = capabilities("cairo"),
    format = "pdf") {
    labels <- as.character(labels)
    if (!length(labels)) return(numeric())
    previous <- grDevices::dev.cur()
    file <- tempfile(fileext = if (identical(format, "png")) ".png" else ".pdf")
    # the device that writes the file: R's Cairo png (600 dpi) or the Cairo package's pdf device
    if (isTRUE(cairo) && identical(format, "png")) {
        grDevices::png(file, width = 2, height = 2, units = "in", res = INTEGRATION_COREGULATION_DPI, type = "cairo")
    } else if (isTRUE(cairo)) {
        Cairo::CairoPDF(file, width = 2, height = 2)
    } else {
        grDevices::pdf(file)
    }
    on.exit({
        grDevices::dev.off()
        if (previous > 1L && previous %in% grDevices::dev.list()) grDevices::dev.set(previous)
        unlink(path.expand(as.character(file)), expand = FALSE)
    }, add = TRUE)
    gp <- grid::gpar(fontsize = size, fontfamily = family)
    1.05 * vapply(labels, function(label) grid::convertWidth(grid::grobWidth(grid::textGrob(label, gp = gp)), "mm", valueOnly = TRUE),
        numeric(1), USE.NAMES = FALSE)
}

#' The font the figure is drawn in, for the settings file: what R's Cairo devices resolve, not what `fc-match sans` says. Given a
#' written pdf, the names of the fonts embedded in it (`/BaseFont`, without the subset prefix); otherwise the font fontconfig gives
#' for "Helvetica", the pattern R's Cairo devices ask for when the family is "sans".
#' @param path NULL, or a pdf written by `Cairo::CairoPDF`.
#' @noRd
integrationCoregulationFontFamily <- function(path = NULL) {
    if (!is.null(path) && file.exists(path)) {
        found <- vapply(grepRaw("/BaseFont */[A-Za-z0-9+_-]+", readBin(path, "raw", file.size(path)), all = TRUE, value = TRUE), rawToChar, "")
        found <- unique(sub("^/BaseFont */([A-Z]{6}[+])?", "", found))
        if (length(found)) return(paste(found, collapse = ", "))
    }
    found <- NA_character_
    if (nzchar(Sys.which("fc-match"))) {
        found <- tryCatch(suppressWarnings(system2("fc-match", c("Helvetica", "--format=%{family}"), stdout = TRUE, stderr = FALSE))[[1L]],
            error = function(e) NA_character_)
    }
    if (is.na(found) || !nzchar(found)) "Helvetica (the system's mapping, not resolved)" else paste0("Helvetica (", found, ")")
}

#' The font size to request so that text is drawn at the minimum size: the Cairo package's pdf device draws 0.5 pt larger.
#' @noRd
integrationCoregulationTextSize <- function(format) {
    INTEGRATION_COREGULATION_TEXT_PT - (if (identical(format, "pdf")) INTEGRATION_COREGULATION_PDF_TEXT_OFFSET else 0)
}

#' How many glyphs a cell holds (KIT-436 D9): `floor((W + gap_x) / pitch_x) * floor((H + gap_y) / pitch_y)`, the pitch of a glyph
#' being its cell plus the gap, or the widest label plus the gap when gene labels are drawn.
#' @param width,height The cell's inner glyph area in mm.
#' @param widths NULL (no labels), or the label widths in mm of the cell's genes in drawing order: a label under a glyph widens
#'   the columns, so the capacity is the number of genes whose widest label among the first k still lets k glyphs fit; with no
#'   labels it is the number of positions.
#' @return The capacity (integer).
#' @noRd
integrationCoregulationCapacity <- function(width, height, widths = NULL) {
    g <- INTEGRATION_COREGULATION_GEOMETRY
    labelled <- !is.null(widths)
    rows <- floor((height + g[["gap_y"]]) / (2 * g[["glyph"]] + (if (labelled) g[["label_height"]] else 0) + g[["gap_y"]]) + 1e-9)
    if (!labelled) return(as.integer(floor((width + g[["gap_x"]]) / (g[["glyph"]] + g[["gap_x"]]) + 1e-9) * rows))
    if (!length(widths) || rows < 1) return(0L)
    pitch <- pmax(g[["glyph"]], cummax(widths)) + g[["gap_x"]]
    feasible <- seq_along(widths) <= floor((width + g[["gap_x"]]) / pitch + 1e-9) * rows
    if (all(feasible)) length(widths) else as.integer(which(!feasible)[[1L]] - 1L)
}

#' Break a text into lines no wider than a width, at spaces.
#' @param measure `function(texts)` giving widths in mm.
#' @noRd
integrationCoregulationWrap <- function(text, width, measure) {
    words <- strsplit(text, " ", fixed = TRUE)[[1L]]
    if (length(words) < 2L) return(text)
    sizes <- measure(c(words, " "))
    space <- sizes[[length(sizes)]]
    sizes <- sizes[-length(sizes)]
    lines <- character()
    current <- words[[1L]]
    used <- sizes[[1L]]
    for (i in seq_along(words)[-1L]) {
        if (used + space + sizes[[i]] > width) {
            lines <- c(lines, current)
            current <- words[[i]]
            used <- sizes[[i]]
        } else {
            current <- paste(current, words[[i]])
            used <- used + space + sizes[[i]]
        }
    }
    paste(c(lines, current), collapse = "\n")
}

#' The side of a glyph as a point's `size` (for a `pdf` with the Cairo package's offsets taken off): a circle (shape 21) is 0.75 and a square (shape 22) 0.6647 of the font size, which is
#' `size * .pt + stroke * .stroke / 2` points; the nominal side is 1 percent above the 2.2 mm minimum (the graphics engine's
#' point is 1/72 inch, ggplot2's `.pt` is 1/72.27).
#' @noRd
integrationCoregulationGlyphSize <- function(shape, pdf = FALSE) {
    circle <- identical(as.integer(shape), 21L)
    fraction <- if (circle) 0.75 else 0.6647
    stroke <- INTEGRATION_COREGULATION_STROKE * (if (pdf) INTEGRATION_COREGULATION_PDF_LINE_SCALE else 1)
    size <- INTEGRATION_COREGULATION_GEOMETRY[["glyph"]] * 1.01 / fraction - stroke * ggplot2::.stroke / 2 / ggplot2::.pt
    # the Cairo package draws a circle's radius 0.5 pt larger: take 1 pt off its diameter (a font size of 1 / 0.75 pt)
    if (pdf && circle) size <- size - (1 / fraction) / ggplot2::.pt
    size
}

#' The words for the two kinds of symbol in the key and the legend text.
#' @noRd
integrationCoregulationKeyTexts <- function(result, texts) {
    fmt <- function(x) format(x, digits = 6, trim = TRUE)
    tau <- c(result$settings$layers$rna$tau, result$settings$layers$protein$tau)
    band <- if (isTRUE(all(tau == 0))) texts[["cor_band_none"]] else if (identical(tau[[1L]], tau[[2L]])) {
        sprintf(texts[["cor_band_none_tau"]], fmt(tau[[1L]]))
    } else {
        sprintf(texts[["cor_band_none_tau"]], sprintf(texts[["cor_fig_tau_both"]], fmt(tau[[1L]]), fmt(tau[[2L]])))
    }
    list(called = sprintf(texts[["cor_fig_key_called"]], fmt(result$settings$alpha)), not_called = sprintf(texts[["cor_fig_key_not"]], band),
        band = band)
}

#' The drawn set of a cell that holds more genes than it has room to name (KIT-439, owner decision B, VAL-1052/VAL-1062): the strongest
#' genes are named in a block of labelled rows at the top, the next ones are drawn as glyphs without a name in the rows below. The
#' labelled rows are the most that still draw as many genes as the minimum share of labelled rows
#' (`INTEGRATION_COREGULATION_LABEL_SHARE`) would draw: `r* = max{ r in [r_share, R] : k(r) + U(r) >= min(n, k(r_share) + U(r_share)) }`,
#' `k(r)` the genes named in `r` rows and `U(r)` the glyphs without a name that fit in the height below them. No label fits (`k = 0`):
#' no labelled block and no reserved rows.
#' @param width,height The cell's inner glyph area in mm.
#' @param widths The label widths of the genes in rank order (all of the cell's genes).
#' @param share The minimum share of the labelled rows that a cell keeps.
#' @return `list(k, u, drawn)`: the genes named, the glyphs without a name, their sum.
#' @noRd
integrationCoregulationBlock <- function(width, height, widths, share = INTEGRATION_COREGULATION_LABEL_SHARE) {
    g <- INTEGRATION_COREGULATION_GEOMETRY
    n <- length(widths)
    pitch_l <- 2 * g[["glyph"]] + g[["label_height"]] + g[["gap_y"]]
    pitch_u <- 2 * g[["glyph"]] + g[["gap_y"]]
    per_unlabelled <- max(1, floor((width + g[["gap_x"]]) / (g[["glyph"]] + g[["gap_x"]]) + 1e-9))
    room <- height + g[["gap_y"]]
    most <- floor(room / pitch_l + 1e-9)
    one <- function(r) {
        k <- if (r < 1) 0L else min(n, integrationCoregulationCapacity(width, r * pitch_l - g[["gap_y"]], widths))
        used <- 0
        if (k > 0L) {
            wmax <- max(g[["glyph"]], max(widths[seq_len(k)]))
            used <- ceiling(k / max(1, floor((width + g[["gap_x"]]) / (wmax + g[["gap_x"]]) + 1e-9)))
        }
        rows <- max(0, floor((room - used * pitch_l) / pitch_u + 1e-9))
        c(k = k, u = min(n - k, rows * per_unlabelled))
    }
    best <- one(0)
    if (most >= 1) {
        first <- max(1, floor(share * most))
        target <- min(n, sum(one(first)))
        best <- one(first)
        for (r in seq(first, most)) if (sum(one(r)) >= target) best <- one(r)
        if (best[["k"]] < 1) best <- one(0)
    }
    list(k = as.integer(best[["k"]]), u = as.integer(best[["u"]]), drawn = as.integer(sum(best)))
}

#' What a cell can draw on a glyph area of a given height: its capacity (the most it draws), and how many of those are named. A cell
#' with no gene labels, or whose genes all fit with their names, is as before; otherwise the block rule of
#' `integrationCoregulationBlock()` decides.
#' @return `list(capacity, k)`.
#' @noRd
integrationCoregulationFit <- function(width, height, widths, n, gene, share) {
    all <- integrationCoregulationCapacity(width, height, widths)
    if (!gene || n <= all) return(list(capacity = all, k = min(n, all)))
    block <- integrationCoregulationBlock(width, height, widths, share)
    list(capacity = block$drawn, k = block$k)
}

#' Positions of the drawn genes of one cell, in mm: the named genes in rows of 7.8 mm, then the genes without a name in rows of 5.4 mm.
#' @param take The cell's drawn rows of the pairs, in rank order; `keys`, `widths`: their keys and label widths; `k`: how many are named.
#' @param y_header The y of the top of the first row; `left` the cell's left edge; `width` its inner width; `clamp` the colour clamp.
#' @noRd
integrationCoregulationPlaceSet <- function(take, keys, widths, k, gene, left, y_header, width, clamp, cell) {
    g <- INTEGRATION_COREGULATION_GEOMETRY
    drawn <- nrow(take)
    frame <- function(index, column, row, pitch_x, wmax, y_top, labelled, label_width) {
        data.frame(pair_id = take$pair_id[index], cell = cell, key = keys[index], x = left + g[["cell_pad"]] + column * pitch_x + wmax / 2,
            y_rna = y_top - g[["glyph"]] / 2, y_protein = y_top - 1.5 * g[["glyph"]],
            y_label = y_top - 2 * g[["glyph"]] - g[["label_height"]] / 2, label_width = label_width, col_in_cell = as.integer(column),
            row_in_cell = as.integer(row), rna_value = clamp(take$rna_log2fc[index]), protein_value = clamp(take$protein_log2fc[index]),
            rna_called = take$rna_called[index] %in% TRUE, protein_called = take$protein_called[index] %in% TRUE, labelled = labelled,
            stringsAsFactors = FALSE)
    }
    parts <- list()
    rows_used <- 0L
    if (k > 0L) {
        wmax <- if (gene) max(g[["glyph"]], max(widths[seq_len(k)])) else g[["glyph"]]
        pitch_x <- wmax + g[["gap_x"]]
        pitch_y <- 2 * g[["glyph"]] + (if (gene) g[["label_height"]] else 0) + g[["gap_y"]]
        per_row <- max(1L, floor((width + g[["gap_x"]]) / pitch_x + 1e-9))
        index <- seq_len(k) - 1L
        row <- index %/% per_row
        rows_used <- as.integer(max(row) + 1L)
        parts[[1L]] <- frame(seq_len(k), index %% per_row, row, pitch_x, wmax, y_header - row * pitch_y, gene,
            if (gene) widths[seq_len(k)] else NA_real_)
    }
    if (drawn > k) {
        pitch_x <- g[["glyph"]] + g[["gap_x"]]
        per_row <- max(1L, floor((width + g[["gap_x"]]) / pitch_x + 1e-9))
        index <- seq_len(drawn - k) - 1L
        row <- index %/% per_row
        y_start <- y_header - rows_used * (2 * g[["glyph"]] + g[["label_height"]] + g[["gap_y"]])
        parts[[length(parts) + 1L]] <- frame(k + seq_len(drawn - k), index %% per_row, rows_used + row, pitch_x, g[["glyph"]],
            y_start - row * (2 * g[["glyph"]] + g[["gap_y"]]), FALSE, NA_real_)
    }
    do.call(rbind, parts)
}

#' Where everything goes on the page, in mm (D9): the cells' sizes and corners, per cell the genes to draw, the capacity and what
#' is not drawn, and each drawn gene's position. The filtered subset is drawn when stage B's factor filter is active. In a cell with
#' more genes than fit with their names the strongest are named and the next ones drawn without a name (B, `label_share`).
#' @param result `integrationCoregulation()`'s value.
#' @param measure NULL, or `function(texts)` giving label widths in mm (a test injects one).
#' @param label_share The minimum share of the labelled rows that a cell keeps (B).
#' @param window NULL for the figure; for a page of the supplement `list(from = )`, the first gene (by rank within the cell, 1-based) of
#'   each outer cell to draw, named by cell: the page draws as many genes with their names as fit.
#' @return A list: the page and cell sizes, `inner` (the glyph area of a cell), `cells`, `placed`, `drawn_pairs`, `limit`, `font`.
#' @noRd
integrationCoregulationLayout <- function(result, preset, labels, measure = NULL, format = "pdf", texts = integrationCoregulationTexts(),
    label_share = INTEGRATION_COREGULATION_LABEL_SHARE, window = NULL) {
    g <- INTEGRATION_COREGULATION_GEOMETRY
    size <- INTEGRATION_COREGULATION_PRESETS[[preset]]
    measure <- measure %||% function(labels) integrationCoregulationTextWidth(labels, size = integrationCoregulationTextSize(format), format = format)
    width <- size[["width"]]
    height <- size[["height"]]
    grid_height <- height - size[["legend"]]
    cell_w <- (width - 2 * g[["margin"]] - g[["row_strip"]]) / 3
    cell_h <- (grid_height - 2 * g[["margin"]] - g[["axis_band"]]) / 3
    inner <- c(width = cell_w - 2 * g[["cell_pad"]], height = cell_h - g[["cell_header"]] - g[["cell_pad"]])
    limit <- result$settings$colour_limit
    clamp <- function(x) pmax(-limit, pmin(limit, x))
    active <- isTRUE(result$settings$filter$active)
    pairs <- result$pairs[result$pairs$tested %in% TRUE, , drop = FALSE]
    if (active) pairs <- pairs[pairs$kept %in% TRUE, , drop = FALSE]
    counts <- if (active) result$counts$subset$cells else result$counts$cells
    cells <- integrationCoregulationCells()
    centre <- "rna_none_protein_none"
    cells$left <- g[["margin"]] + g[["row_strip"]] + (cells$column - 1) * cell_w
    cells$top <- grid_height - g[["margin"]] - (cells$row - 1) * cell_h
    cells$count <- as.integer(counts[cells$cell])
    cells$n <- as.integer(vapply(cells$cell, function(cell) sum(pairs$cell %in% cell), numeric(1)))
    cells$capacity <- 0L
    cells$drawn <- 0L
    cells$named <- 0L
    cells$more <- 0L
    cells$from <- 1L
    cells$to <- 0L
    cells$header_extra <- 0
    cells$more_label <- ""
    gene <- identical(labels, "gene")
    lines_of <- function(text) length(strsplit(text, "\n", fixed = TRUE)[[1L]])
    wrapped <- function(text) if (measure(text) > inner[["width"]] + 1e-9) integrationCoregulationWrap(text, inner[["width"]], measure) else text
    placed <- list()
    for (i in which(cells$cell != centre)) {
        set <- pairs[which(pairs$cell %in% cells$cell[[i]]), , drop = FALSE]
        set <- set[order(set$rank), , drop = FALSE]
        n_all <- nrow(set)
        from <- if (is.null(window)) 1L else as.integer(window$from[[cells$cell[[i]]]])
        keep <- if (from <= n_all) seq.int(from, n_all) else integer()
        set <- set[keep, , drop = FALSE]
        n <- length(keep)
        keys <- as.character(set$gene_key)
        widths <- if (gene) (if (n) measure(keys) else numeric()) else NULL
        extra <- 0
        if (is.null(window)) {
            fit <- integrationCoregulationFit(inner[["width"]], inner[["height"]], widths, n, gene, label_share)
            if (n > fit$capacity) {
                # the "+ n more not drawn" line must fit the cell: measured for the largest number it can carry (n), and wrapped at the
                # cell's inner width when it does not, which takes one more text line from the cell's glyph area per extra line
                extra <- (lines_of(wrapped(sprintf(texts[["cor_fig_more"]], n))) - 1L) * g[["label_height"]]
                if (extra > 0) fit <- integrationCoregulationFit(inner[["width"]], inner[["height"]] - extra, widths, n, gene, label_share)
            }
            drawn <- as.integer(min(n, fit$capacity))
            named <- as.integer(min(fit$k, drawn))
            capacity <- fit$capacity
            note <- if (n > drawn) wrapped(sprintf(texts[["cor_fig_more"]], n - drawn)) else ""
        } else {
            # a supplement page: the range line is measured for the widest numbers it can carry and wrapped like the "more" line
            extra <- if (n > 0L) (lines_of(wrapped(sprintf(texts[["cor_fig_range"]], from, n_all, n_all))) - 1L) * g[["label_height"]] else 0
            capacity <- integrationCoregulationCapacity(inner[["width"]], inner[["height"]] - extra, widths)
            drawn <- as.integer(min(n, capacity))
            named <- drawn
            note <- if (n_all == 0L) "" else if (n == 0L) texts[["cor_fig_all_shown"]] else
                wrapped(sprintf(texts[["cor_fig_range"]], from, from + drawn - 1L, n_all))
        }
        cells$capacity[[i]] <- as.integer(capacity)
        cells$drawn[[i]] <- drawn
        cells$named[[i]] <- if (gene) named else 0L
        cells$more[[i]] <- as.integer(n - drawn)
        cells$from[[i]] <- from
        cells$to[[i]] <- as.integer(from + drawn - 1L)
        cells$header_extra[[i]] <- extra
        cells$more_label[[i]] <- note
        if (drawn < 1L) next
        placed[[length(placed) + 1L]] <- integrationCoregulationPlaceSet(set[seq_len(drawn), , drop = FALSE], keys[seq_len(drawn)], widths,
            named, gene, cells$left[[i]], cells$top[[i]] - g[["cell_header"]] - extra, inner[["width"]], clamp, cells$cell[[i]])
    }
    placed <- if (length(placed)) do.call(rbind, placed) else data.frame(pair_id = character(), cell = character(), key = character(),
        x = numeric(), y_rna = numeric(), y_protein = numeric(), y_label = numeric(), label_width = numeric(), col_in_cell = integer(),
        row_in_cell = integer(), rna_value = numeric(), protein_value = numeric(), rna_called = logical(), protein_called = logical(),
        labelled = logical(), stringsAsFactors = FALSE)
    rownames(placed) <- NULL
    list(preset = preset, labels = labels, format = format, label_share = label_share, width_mm = width, height_mm = height,
        grid_height_mm = grid_height, legend_height_mm = size[["legend"]], cell_width = cell_w, cell_height = cell_h, inner = inner,
        cells = cells, placed = placed, drawn_pairs = placed$pair_id, limit = limit, active = active, font = integrationCoregulationFontFamily())
}

#' The static figure (KIT-439): the nine cells of D5 with their counts, a glyph per gene (two stacked symbols: a circle where the
#' layer is called and a square where it is not; the fill is the clamped log2 fold change), the legend block, drawn in mm at the
#' preset's physical size so that nothing is scaled later.
#' @param result `integrationCoregulation()`'s value.
#' @param preset `"single"` (84 x 120 mm) or `"double"` (177 x 150 mm).
#' @param labels `"gene"` (the gene key under each glyph) or `"none"`.
#' @param texts The strings.
#' @param measure NULL, or `function(texts)` giving label widths in mm (a test injects one).
#' @param format The file format the figure is for (`"pdf"` or `"png"`): text is measured on the device that writes it.
#' @param label_share The minimum share of the labelled rows that a crowded cell keeps (B).
#' @return A patchwork object with attributes `coregulation_layout` (`integrationCoregulationLayout()`'s value), `coregulation_parts` (`grid`, `legend`; not named `layout`, which is a property of a ggplot object) and `coregulation_text` (every text drawn: part, position, label, size).
#' @noRd
integrationCoregulationPlot <- function(result, preset = "double", labels = "gene", texts = integrationCoregulationTexts(), measure = NULL,
    format = "pdf", label_share = INTEGRATION_COREGULATION_LABEL_SHARE) {
    integrationCoregulationCheckOptions(preset, labels, format, texts)
    measure <- measure %||% function(labels) integrationCoregulationTextWidth(labels, size = integrationCoregulationTextSize(format), format = format)
    layout <- integrationCoregulationLayout(result, preset, labels, measure, format, texts, label_share)
    integrationCoregulationDraw(result, layout, preset, labels, texts, measure, format)
}

#' Draw a laid-out page (the figure, or a page of the supplement when `page = c(page, pages)`).
#' @param layout `integrationCoregulationLayout()`'s value.
#' @noRd
integrationCoregulationDraw <- function(result, layout, preset, labels, texts, measure, format, page = NULL) {
    pdf <- identical(format, "pdf")
    line_mm <- INTEGRATION_COREGULATION_LINE_MM * (if (pdf) INTEGRATION_COREGULATION_PDF_LINE_SCALE else 1)
    stroke <- INTEGRATION_COREGULATION_STROKE * (if (pdf) INTEGRATION_COREGULATION_PDF_LINE_SCALE else 1)
    offset <- if (pdf) INTEGRATION_COREGULATION_PDF_TEXT_OFFSET else 0
    g <- INTEGRATION_COREGULATION_GEOMETRY
    pt <- INTEGRATION_COREGULATION_TEXT_PT
    fmt <- function(x) format(x, digits = 6, trim = TRUE)
    width <- layout$width_mm
    limit <- layout$limit
    cells <- layout$cells
    centre <- "rna_none_protein_none"
    wrap <- function(text, mm) integrationCoregulationWrap(text, mm, measure)
    boxes <- list()
    part <- "grid"
    text_layer <- function(data, size = pt, angle = 0, hjust = 0.5) {
        if (!nrow(data)) return(NULL)
        boxes[[length(boxes) + 1L]] <<- data.frame(part = part, x = data$x, y = data$y, label = data$label, size = size, angle = angle,
            hjust = hjust, stringsAsFactors = FALSE)
        ggplot2::geom_text(data = data, mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label), size = (size - offset) / ggplot2::.pt,
            angle = angle, hjust = hjust, vjust = 0.5, family = "sans", lineheight = 0.9)
    }
    point_layer <- function(data, shape, fill = NULL) {
        if (!nrow(data)) return(NULL)
        common <- list(data = data, shape = shape, size = integrationCoregulationGlyphSize(shape, pdf), stroke = stroke,
            colour = "grey20")
        if (is.null(fill)) {
            do.call(ggplot2::geom_point, c(list(mapping = ggplot2::aes(x = .data$x, y = .data$y, fill = .data$value)), common))
        } else {
            do.call(ggplot2::geom_point, c(list(mapping = ggplot2::aes(x = .data$x, y = .data$y), fill = fill), common))
        }
    }
    rect_layer <- function(data, fill = NA, colour = "grey25") {
        ggplot2::geom_rect(data = data, mapping = ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
            fill = fill, colour = colour, linewidth = line_mm)
    }
    fill_scale <- function() ggplot2::scale_fill_gradientn(colours = rev(RColorBrewer::brewer.pal(11, "RdBu")), limits = c(-limit, limit),
        na.value = "grey70", guide = "none")
    frame <- function(w, h) list(ggplot2::coord_cartesian(xlim = c(0, w), ylim = c(0, h), expand = FALSE),
        ggplot2::theme_void(base_size = pt), ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0), legend.position = "none"))
    # ---- the grid: headers, the nine cells with their counts, the glyphs
    box <- data.frame(xmin = cells$left, xmax = cells$left + layout$cell_width, ymin = cells$top - layout$cell_height, ymax = cells$top,
        cell = cells$cell, stringsAsFactors = FALSE)
    # the two axes, each drawn once: one continuous line with an arrowhead at the "higher" end and one label (no grid lines, no
    # per-cell axis text). The x axis runs along the bottom of the nine cells, the y axis along their left.
    left <- g[["margin"]] + g[["row_strip"]]
    bottom <- g[["margin"]] + g[["axis_band"]]
    x_axis <- data.frame(x = left, xend = width - g[["margin"]], y = bottom - 2, yend = bottom - 2)
    y_axis <- data.frame(x = left - 2.2, xend = left - 2.2, y = bottom, yend = layout$grid_height_mm - g[["margin"]])
    axis_label <- data.frame(x = c((left + width - g[["margin"]]) / 2, g[["margin"]] + 1.6),
        y = c(g[["margin"]] + 1.6, (bottom + layout$grid_height_mm - g[["margin"]]) / 2),
        label = c(texts[["cor_fig_axis_rna"]], texts[["cor_fig_axis_protein"]]), stringsAsFactors = FALSE)
    axis_arrow <- grid::arrow(length = grid::unit(1.6, "mm"), type = "closed")
    axis_layer <- function(data) ggplot2::geom_segment(data = data, mapping = ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y,
        yend = .data$yend), arrow = axis_arrow, arrow.fill = "grey25", colour = "grey25", linewidth = line_mm,
        lineend = "butt", linejoin = "mitre")
    count_text <- data.frame(x = cells$left + g[["cell_pad"]], y = cells$top - 1.4, label = sprintf(texts[["cor_fig_count"]], cells$count),
        stringsAsFactors = FALSE)
    over <- nzchar(cells$more_label)
    more_lines <- strsplit(cells$more_label[over], "\n", fixed = TRUE)
    more_text <- data.frame(x = rep(cells$left[over] + g[["cell_pad"]], lengths(more_lines)),
        y = rep(cells$top[over], lengths(more_lines)) - 3.8 - unlist(lapply(lengths(more_lines), function(k) (seq_len(k) - 1L) * g[["label_height"]])),
        label = unlist(more_lines), stringsAsFactors = FALSE)
    is_centre <- cells$cell == centre
    centre_text <- data.frame(x = cells$left[is_centre] + layout$cell_width / 2, y = cells$top[is_centre] - layout$cell_height / 2,
        label = wrap(sprintf(texts[["cor_fig_centre"]], cells$count[is_centre]), (layout$cell_width - 2) * pt / 8), stringsAsFactors = FALSE)
    placed <- layout$placed
    glyphs <- rbind(data.frame(x = placed$x, y = placed$y_rna, value = placed$rna_value, called = placed$rna_called),
        data.frame(x = placed$x, y = placed$y_protein, value = placed$protein_value, called = placed$protein_called))
    named <- placed[placed$labelled, , drop = FALSE]
    gene_text <- data.frame(x = named$x, y = named$y_label, label = named$key, stringsAsFactors = FALSE)
    grid_plot <- ggplot2::ggplot() + rect_layer(box[is_centre, ], fill = "grey95", colour = NA) +
        axis_layer(x_axis) + axis_layer(y_axis) + text_layer(axis_label[1L, ]) + text_layer(axis_label[2L, ], angle = 90) +
        text_layer(count_text, hjust = 0) + text_layer(more_text, hjust = 0) +
        text_layer(centre_text, size = 8) + point_layer(glyphs[!glyphs$called, ], 22) + point_layer(glyphs[glyphs$called, ], 21) +
        (if (identical(labels, "gene")) text_layer(gene_text)) + fill_scale() + frame(width, layout$grid_height_mm)
    # ---- the legend block: the colour bar with its end labels, the shape key, the glyph key
    part <- "legend"
    keys <- integrationCoregulationKeyTexts(result, texts)
    single <- identical(preset, "single")
    bar_width <- if (single) 40 else 50
    bar_y <- if (single) c(20.2, 23.7) else c(10.5, 14)
    title_y <- if (single) 26.2 else 17.8
    label_y <- if (single) 18.2 else 8
    key_x <- if (single) g[["margin"]] else 62
    key_y <- if (single) c(14, 9) else c(15, 9.5)
    key_width <- if (single) width - g[["margin"]] - key_x - 4 else 128 - key_x - 4
    glyph_x <- if (single) 49.2 else 127.4
    glyph_y <- if (single) c(23, 20.8) else c(15, 12.8)
    steps <- 60L
    edges <- seq(g[["margin"]], g[["margin"]] + bar_width, length.out = steps + 1L)
    bar <- data.frame(xmin = edges[-(steps + 1L)], xmax = edges[-1L], ymin = bar_y[[1L]], ymax = bar_y[[2L]],
        value = -limit + (seq_len(steps) - 0.5) * 2 * limit / steps)
    bar_outline <- data.frame(xmin = g[["margin"]], xmax = g[["margin"]] + bar_width, ymin = bar_y[[1L]], ymax = bar_y[[2L]])
    left_text <- data.frame(x = c(g[["margin"]], key_x + 3, key_x + 3, glyph_x + 3, glyph_x + 3),
        y = c(title_y, key_y[[1L]], key_y[[2L]], glyph_y[[1L]], glyph_y[[2L]]),
        label = c(texts[["cor_fig_bar_title"]], wrap(keys$called, key_width), wrap(keys$not_called, key_width), texts[["cor_fig_key_top"]],
            texts[["cor_fig_key_bottom"]]), stringsAsFactors = FALSE)
    low_text <- data.frame(x = g[["margin"]], y = label_y, label = sprintf(texts[["cor_fig_bar_low"]], fmt(limit)), stringsAsFactors = FALSE)
    high_text <- data.frame(x = g[["margin"]] + bar_width, y = label_y, label = sprintf(texts[["cor_fig_bar_high"]], fmt(limit)),
        stringsAsFactors = FALSE)
    zero_text <- data.frame(x = g[["margin"]] + bar_width / 2, y = label_y, label = "0", stringsAsFactors = FALSE)
    # a supplement page says which page it is, at the right end of the legend's top line (clear of the axis labels and of the keys)
    page_text <- if (is.null(page)) data.frame(x = numeric(), y = numeric(), label = character()) else
        data.frame(x = width - g[["margin"]], y = if (single) 26.4 else 18.4, label = sprintf(texts[["cor_fig_page"]], page[[1L]], page[[2L]]),
            stringsAsFactors = FALSE)
    samples <- data.frame(x = c(key_x + 1.4, key_x + 1.4, glyph_x, glyph_x), y = c(key_y, glyph_y), value = 0)
    legend_plot <- ggplot2::ggplot() + ggplot2::geom_rect(data = bar, mapping = ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
        ymin = .data$ymin, ymax = .data$ymax, fill = .data$value), colour = NA, linewidth = line_mm) +
        rect_layer(bar_outline) + text_layer(left_text, hjust = 0) + text_layer(low_text, hjust = 0) + text_layer(high_text, hjust = 1) +
        text_layer(zero_text) + text_layer(page_text, hjust = 1) + point_layer(samples[1, ], 21, "grey85") + point_layer(samples[-1, ], 22, "grey85") + fill_scale() +
        frame(width, layout$legend_height_mm)
    plot <- patchwork::wrap_plots(grid_plot, legend_plot, ncol = 1L, heights = c(layout$grid_height_mm, layout$legend_height_mm)) +
        patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0)))
    attr(plot, "coregulation_layout") <- layout
    attr(plot, "coregulation_parts") <- list(grid = grid_plot, legend = legend_plot)
    attr(plot, "coregulation_text") <- do.call(rbind, boxes)
    plot
}
#' A function that measures each distinct text once (the layout of a long supplement asks for the same keys on every page).
#' @noRd
integrationCoregulationMemoise <- function(measure) {
    force(measure)   # the caller re-binds its own `measure` to the result: an unforced promise would call itself
    cache <- new.env(parent = emptyenv())
    function(x) {
        x <- as.character(x)
        key <- paste0("k:", x)   # an empty or NA text is not a valid environment name by itself
        miss <- !duplicated(x) & !vapply(key, exists, logical(1), envir = cache, inherits = FALSE)
        if (any(miss)) {
            size <- measure(x[miss])
            for (j in seq_along(size)) assign(key[miss][[j]], size[[j]], envir = cache)
        }
        unname(vapply(key, get, numeric(1), envir = cache, inherits = FALSE))
    }
}

#' The pages of the supplementary pdf (KIT-439, owner decision C, VAL-1052/VAL-1062): every tested pair of the eight cells outside the
#' centre, or only the kept subset when the factor filter is on (the centre cell's genes are in the tables only), named, in the order
#' of the cells, as many per page and cell as fit with their names. Text is measured on the pdf device. It stops before anything is
#' written when a gene name is wider than a cell (no page could take it) or when the pages would pass `max_pages`.
#' @param max_pages The most pages the supplement may have.
#' @return `list(layouts, n_pages, universe, pair_page, measure)`: the layout of each page, the number of pages and of genes drawn, the page of
#'   each gene (`pair_id`, `page`) and the (memoised) measure.
#' @noRd
integrationCoregulationPages <- function(result, preset, labels, texts = integrationCoregulationTexts(), measure = NULL,
    max_pages = INTEGRATION_COREGULATION_SUPPLEMENT_MAX_PAGES, label_share = INTEGRATION_COREGULATION_LABEL_SHARE) {
    integrationCoregulationCheckOptions(preset, labels, "pdf", texts)
    measure <- integrationCoregulationMemoise(measure %||% function(labels) integrationCoregulationTextWidth(labels,
        size = integrationCoregulationTextSize("pdf"), format = "pdf"))
    outer <- setdiff(integrationCoregulationCells()$cell, "rna_none_protein_none")
    from <- stats::setNames(rep(1L, length(outer)), outer)
    layouts <- list()
    repeat {
        page <- integrationCoregulationLayout(result, preset, labels, measure, "pdf", texts, label_share, window = list(from = from))
        layouts[[length(layouts) + 1L]] <- page
        at <- match(outer, page$cells$cell)
        to <- stats::setNames(page$cells$to[at], outer)
        n <- page$cells$n[at]
        if (all(to >= n)) break
        if (all(to < from)) {
            # no page can take the next gene of any cell: a name wider than the cell
            keys <- unlist(lapply(outer[to < n], function(cell) {
                pairs <- result$pairs[result$pairs$tested %in% TRUE & result$pairs$cell %in% cell, , drop = FALSE]
                if (isTRUE(result$settings$filter$active)) pairs <- pairs[pairs$kept %in% TRUE, , drop = FALSE]
                as.character(pairs$gene_key[order(pairs$rank)])[from[[cell]]]
            }))
            wide <- keys[measure(keys) > page$inner[["width"]] + 1e-9]
            integrationGuiRefuse(sprintf(texts[["cor_fig_refusal_supplement_wide"]], if (length(wide)) wide[[1L]] else keys[[1L]]),
                "integration_coregulation_supplement")
        }
        if (length(layouts) >= max_pages) {
            integrationGuiRefuse(sprintf(texts[["cor_fig_refusal_supplement_cap"]], max_pages), "integration_coregulation_supplement")
        }
        from <- to + 1L
    }
    ids <- lapply(layouts, function(l) l$drawn_pairs)
    list(layouts = layouts, n_pages = length(layouts), universe = sum(layouts[[1L]]$cells$n[layouts[[1L]]$cells$cell != "rna_none_protein_none"]),
        pair_page = data.frame(pair_id = unlist(ids), page = rep(seq_along(ids), lengths(ids)), stringsAsFactors = FALSE), measure = measure)
}

#' Write the supplementary pages as one multi-page pdf with the Cairo package's `CairoPDF`.
#' @param pages `integrationCoregulationPages()`'s value.
#' @return `list(path, device)`.
#' @noRd
integrationCoregulationWriteSupplement <- function(result, pages, path, preset, labels, texts = integrationCoregulationTexts(),
    cairo = capabilities("cairo")) {
    if (!isTRUE(cairo) || !rlang::is_installed("Cairo")) integrationGuiRefuse(texts[["cor_fig_refusal_supplement_cairo"]], "integration_coregulation_cairo")
    first <- pages$layouts[[1L]]
    Cairo::CairoPDF(path, width = first$width_mm / 25.4, height = first$height_mm / 25.4, bg = "white")
    opened <- grDevices::dev.cur()
    tryCatch(for (i in seq_len(pages$n_pages)) {
        print(integrationCoregulationDraw(result, pages$layouts[[i]], preset, labels, texts, pages$measure, "pdf", page = c(i, pages$n_pages)))
    }, finally = if (opened %in% grDevices::dev.list()) grDevices::dev.off(opened))
    checkWorkflowFigureFiles(path, "the supplementary pdf was not written")
    list(path = path, device = paste0("Cairo::CairoPDF (Cairo ", utils::packageDescription("Cairo")$Version, ")"))
}

#' Write the figure to a file at its physical size. A pdf is written with the Cairo package's `CairoPDF` (fractional-point placement, fonts embedded) or not at all:
#' a plain `pdf` device does not embed its base fonts, so without Cairo the pdf is refused with a sentence that offers the png. A png
#' is written by R's Cairo png device at 600 dpi (the font the layout measures), or by `ggsave`'s own device where there is no Cairo.
#' @param plot `integrationCoregulationPlot()`'s value.
#' @param path The file.
#' @param format `"pdf"` or `"png"`; it must be the format the plot was built for (`integrationCoregulationPlot(format =)`), else this stops.
#' @param cairo Whether Cairo graphics are available; an argument so that the refusal can be tested.
#' @return `list(path, device)`: the file and the device that wrote it.
#' @noRd
integrationCoregulationWriteFigure <- function(plot, path, format, cairo = capabilities("cairo"), texts = integrationCoregulationTexts()) {
    layout <- attr(plot, "coregulation_layout")
    # the label widths in the layout were measured on the device of `layout$format`: writing on another would draw them wrongly
    if (!identical(layout$format, format)) {
        message <- if (is.null(layout)) "The plot was not built by integrationCoregulationPlot()." else
            sprintf("The figure was laid out for %s and cannot be written as %s: build it with `format = \"%s\"`.", layout$format, format, format)
        stop(structure(class = c("integration_coregulation_format", "error", "condition"), list(message = message, call = NULL)))
    }
    if (identical(format, "pdf")) {
        if (!isTRUE(cairo) || !rlang::is_installed("Cairo")) integrationGuiRefuse(texts[["cor_fig_refusal_cairo"]], "integration_coregulation_cairo")
        # the Cairo package's pdf device places glyphs and lines at fractional points and embeds the fonts it uses; R's cairo_pdf
        # rounds to whole points
        Cairo::CairoPDF(path, width = layout$width_mm / 25.4, height = layout$height_mm / 25.4, bg = "white")
        opened <- grDevices::dev.cur()
        tryCatch(print(plot), finally = if (opened %in% grDevices::dev.list()) grDevices::dev.off(opened))
        device <- paste0("Cairo::CairoPDF (Cairo ", utils::packageDescription("Cairo")$Version, ")")
    } else {
        if (isTRUE(cairo)) {
            # R's Cairo png: the device that the layout measures the labels on for a png (ragg would take another font)
            png <- function(filename, width, height, bg = "white", ...) grDevices::png(filename, width = width, height = height, units = "in",
                res = INTEGRATION_COREGULATION_DPI, bg = bg, type = "cairo")
            ggplot2::ggsave(path, plot, device = png, width = layout$width_mm, height = layout$height_mm, units = "mm", bg = "white")
            device <- "grDevices::png (type = cairo, 600 dpi)"
        } else {
            ggplot2::ggsave(path, plot, width = layout$width_mm, height = layout$height_mm, units = "mm", dpi = INTEGRATION_COREGULATION_DPI,
                bg = "white")
            device <- if (rlang::is_installed("ragg")) "ragg::agg_png" else paste0("grDevices::png (bitmapType ", getOption("bitmapType"), ")")
        }
    }
    checkWorkflowFigureFiles(path, "the co- and anti-regulation figure was not written")
    list(path = path, device = device)
}

#' The identity of an export (KIT-439 section 4): its settings and inputs (the result's settings carry the comparison, the
#' threshold, the colour limit, the filter, each layer's test and the input manifests' sha256), the figure's size, labels and
#' format, and the model's entity id when the factor filter is on.
#' @noRd
integrationCoregulationExportIdentity <- function(result, preset, labels, format, model_reference = NULL,
    label_share = INTEGRATION_COREGULATION_LABEL_SHARE, supplement = FALSE) {
    digest::digest(list(schema = "multischolar.integration_coregulation_export.v1", settings = result$settings, preset = preset,
        labels = labels, format = format, model = model_reference$entity_id, label_share = label_share, supplement = isTRUE(supplement)),
        algo = "sha256")
}

#' One value of the settings or summary table as text.
#' @noRd
integrationCoregulationCell <- function(x) {
    if (is.null(x) || !length(x)) return(NA_character_)
    paste(vapply(x, function(v) if (is.na(v)) "NA" else if (is.numeric(v)) format(v, digits = 15, trim = TRUE) else as.character(v), ""),
        collapse = "; ")
}

#' The three tables of the export as data frames: the features (one row per feature of both layers, with the pair's values), the
#' summary (D10's counts and statistics, long) and the settings.
#' @param layout `integrationCoregulationLayout()`'s value of the figure written.
#' @param device,font The device that wrote the figure and the font family it used.
#' @noRd
integrationCoregulationTables <- function(result, layout, preset, labels, format, model_reference, device, font, pages = NULL,
    supplement_file = NA_character_) {
    f <- result$features
    p <- result$pairs
    at <- match(f$pair_id, p$pair_id)
    rna <- f$layer == "rna"
    pair_value <- function(rna_column, protein_column) ifelse(rna, p[[rna_column]][at], p[[protein_column]][at])
    features <- data.frame(layer = f$layer, feature_id = f$feature_id, display_name = f$display_name, class = f$class, level = f$level,
        pair_id = f$pair_id, gene_key = p$gene_key[at], log2fc = f$log2fc, p_value = pair_value("rna_p", "protein_p"), padj = f$padj,
        tested = f$tested, called = f$called, direction = f$direction, pair_tested = p$tested[at], cell = p$cell[at], rank = p$rank[at],
        clamped = pair_value("rna_clamped", "protein_clamped"), drawn = ifelse(is.na(f$pair_id), NA, f$pair_id %in% layout$drawn_pairs),
        labelled = ifelse(is.na(f$pair_id), NA, ifelse(f$pair_id %in% layout$drawn_pairs,
            f$pair_id %in% layout$placed$pair_id[layout$placed$labelled], NA)), stringsAsFactors = FALSE)
    if (!is.null(pages)) features$supplement_page <- pages$pair_page$page[match(f$pair_id, pages$pair_page$pair_id)]
    if (isTRUE(result$settings$filter$active)) {
        features$weight <- pair_value("rna_weight", "protein_weight")
        features$kept <- p$kept[at]
    }
    for (column in names(features)[vapply(features, is.character, logical(1))]) features[[column]] <- gsub("[\t\r\n]+", " ", features[[column]])
    summary_rows <- function(set, counts, summary, extra = NULL) {
        add <- function(group, item, value) data.frame(set = set, group = group, item = item, value = vapply(value, integrationCoregulationCell, ""),
            stringsAsFactors = FALSE)
        agree <- function(prefix, a) add("statistics", paste0(prefix, names(a)), unname(a))
        rbind(add("cells", names(counts$cells), unname(as.list(counts$cells))), add("pairs", "tested_pairs", list(counts$pairs)),
            add("clamped", names(counts$clamped), unname(as.list(counts$clamped))),
            add("statistics", c("n", "pearson", "spearman"), list(summary$n, summary$pearson, summary$spearman)),
            agree("agreement_", summary$agreement), agree("sign_agreement_", summary$sign_agreement), extra)
    }
    counts <- result$counts
    classes <- counts$classes
    context <- rbind(
        data.frame(set = "all", group = "classes", item = paste(classes$layer, classes$class), value = as.character(classes$n), stringsAsFactors = FALSE),
        data.frame(set = "all", group = "not_tested", item = names(counts$not_tested), value = as.character(counts$not_tested), stringsAsFactors = FALSE),
        data.frame(set = "all", group = "zero_fc_called", item = names(counts$zero_fc_called), value = as.character(counts$zero_fc_called),
            stringsAsFactors = FALSE),
        do.call(rbind, lapply(names(counts$one_layer), function(key) data.frame(set = "all", group = "one_layer",
            item = paste(key, names(counts$one_layer[[key]])), value = as.character(counts$one_layer[[key]]), stringsAsFactors = FALSE))))
    summary <- rbind(summary_rows("all", counts, result$summary, context), if (isTRUE(result$settings$filter$active)) {
        weight_sign <- result$summary$subset$weight_sign
        summary_rows("subset", counts$subset, result$summary$subset, data.frame(set = "subset", group = "weight_sign",
            item = c("n", "same"), value = as.character(c(weight_sign$n, weight_sign$same)), stringsAsFactors = FALSE))
    })
    s <- result$settings
    layer <- function(key) {
        l <- s$layers[[key]]
        stats::setNames(list(l$omic, l$view, l$model$model, l$model$formula, l$tau, l$threshold, l$significance_method, l$model$adjustment,
            l$manifest_sha256), paste0(key, c("_omic", "_view", "_model", "_formula", "_tau", "_threshold", "_significance_method",
            "_adjustment", "_manifest_sha256")))
    }
    cairo_version <- tryCatch(grDevices::grSoftVersion()[["cairo"]], error = function(e) NA_character_)
    entries <- c(list(comparison = s$comparison$name, comparison_protein_name = s$comparison$protein_name, expression = s$comparison$expression,
        weights = paste(names(s$comparison$weights), vapply(s$comparison$weights, integrationCoregulationCell, ""), sep = "=", collapse = "; "),
        higher_in = paste(s$comparison$higher_in, collapse = "; "), than = paste(s$comparison$than, collapse = "; "), alpha = s$alpha,
        alpha_source = s$alpha_source, colour_limit = s$colour_limit, colour_limit_source = s$colour_limit_source,
        filter_active = s$filter$active, filter_factor = s$filter$factor, filter_top_n = s$filter$top_n, filter_reason = s$filter$reason,
        model_reference = model_reference$entity_id), layer("rna"), layer("protein"), list(tested_pairs = s$tested_pairs,
        package_version = s$package_version, preset = preset, size_mm = paste(layout$width_mm, layout$height_mm, sep = " x "), labels = labels,
        label_share = layout$label_share, format = format, font_family = font, figure_device = device, cairo_version = cairo_version,
        pairs_drawn = length(layout$drawn_pairs), pairs_not_drawn = sum(layout$cells$count) - length(layout$drawn_pairs)),
        if (!is.null(pages)) list(supplement_file = supplement_file, supplement_pages = pages$n_pages))
    settings <- data.frame(setting = names(entries), value = vapply(entries, integrationCoregulationCell, ""), stringsAsFactors = FALSE,
        row.names = NULL)
    list(features = features, summary = summary, settings = settings)
}

#' The draft legend of the figure as lines of text (KIT-436 E6; the owner rewrites it): the key, the colour scale, the summary
#' sentences, the notices and every caveat of D10 and D4.
#' @noRd
integrationCoregulationLegendText <- function(result, layout, preset, format, texts, pages = NULL, supplement_file = NA_character_) {
    fmt <- function(x) format(x, digits = 6, trim = TRUE)
    s <- integrationCoregulationSentences(result, texts)
    keys <- integrationCoregulationKeyTexts(result, texts)
    active <- isTRUE(result$settings$filter$active)
    # With the filter on, the statistics after the subset line are the subset's own (the same sentences the Results tab shows).
    subset_s <- if (active) {
        inner <- result
        inner$summary <- result$summary$subset
        inner$summary$subset <- result$summary$subset
        integrationCoregulationSentences(inner, texts)
    }
    clamped <- if (active) result$counts$subset$clamped else result$counts$clamped
    centre <- layout$cells$count[layout$cells$cell == "rna_none_protein_none"]
    over <- sum(layout$cells$more)
    c(texts[["cor_fig_legend_title"]], "", sprintf(texts[["cor_fig_legend_glyph"]], fmt(result$settings$alpha), keys$band),
        texts[["cor_fig_legend_grid"]], unname(s[["caption"]]), sprintf(texts[["cor_colour_limit"]], fmt(layout$limit), fmt(layout$limit)),
        texts[["cor_colour_note"]], sprintf(texts[["cor_clamped"]], sum(clamped)),
        sprintf(texts[["cor_fig_legend_size"]], texts[[paste0("cor_fig_preset_", preset)]], texts[[paste0("cor_fig_format_", format)]]),
        sprintf(texts[["cor_fig_legend_drawn"]], centre + over, centre, over),
        if (identical(layout$labels, "gene") && any(!layout$placed$labelled)) sprintf(texts[["cor_fig_legend_ranked"]], sum(!layout$placed$labelled)),
        if (!is.null(pages)) sprintf(texts[["cor_fig_legend_supplement"]], pages$n_pages, supplement_file), "",
        if (active) texts[["cor_legend_all_pairs"]],
        unname(s[c("correlation", "agreement_counts", "agreement", "sign")]),
        if (active) c(unname(s["subset"]), unname(subset_s[c("correlation", "agreement_counts", "agreement", "sign")]),
            unname(s[c("weight_sign", "filter_limit")])), "",
        vapply(result$notices, function(notice) notice$text, ""), if (length(result$notices)) "", unname(texts[INTEGRATION_COREGULATION_CAVEATS]))
}

#' The file names of one figure variant: the figure and its tables and legend carry the variant's `<preset>_<labels>_<format>`, so that a
#' second save with other options does not overwrite the description of the first.
#' @noRd
integrationCoregulationNames <- function(preset, labels, format) {
    variant <- sprintf("%s_%s_%s", preset, labels, format)
    list(figure = sprintf("coregulation_%s_%s.%s", preset, labels, format), pairs = sprintf("coregulation_pairs_%s.tsv", variant),
        summary = sprintf("coregulation_summary_%s.tsv", variant), settings = sprintf("coregulation_settings_%s.tsv", variant),
        legend = sprintf("coregulation_legend_%s.txt", variant), supplement = sprintf("coregulation_supplement_%s.pdf", variant))
}

#' Write the export into two folders: the figure and its legend text (plots), the three tables (tables). Used by the save as the
#' publication's producer, and by the tests on two independent staging folders.
#' @return The display: the figure, the tables and the legend, by file name.
#' @noRd
integrationCoregulationWriteExport <- function(result, plots_dir, tables_dir, preset, labels, format, model_reference = NULL,
    texts = integrationCoregulationTexts(), cairo = capabilities("cairo"), measure = NULL,
    label_share = INTEGRATION_COREGULATION_LABEL_SHARE, pages = NULL) {
    names <- integrationCoregulationNames(preset, labels, format)
    plot <- integrationCoregulationPlot(result, preset, labels, texts, measure, format, label_share)
    layout <- attr(plot, "coregulation_layout")
    figure <- file.path(plots_dir, names$figure)
    written <- integrationCoregulationWriteFigure(plot, figure, format, cairo, texts)
    font <- integrationCoregulationFontFamily(if (identical(format, "pdf")) figure)
    supplement <- if (!is.null(pages)) integrationCoregulationWriteSupplement(result, pages, file.path(plots_dir, names$supplement), preset,
        "gene", texts, cairo)   # the supplement is always labelled (plan rev 2), whatever the figure's `labels`
    tables <- integrationCoregulationTables(result, layout, preset, labels, format, model_reference, written$device, font, pages,
        names$supplement)
    write <- function(table, name) {
        path <- file.path(tables_dir, name)
        utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
        path
    }
    files <- c(write(tables$features, names$pairs), write(tables$summary, names$summary), write(tables$settings, names$settings))
    legend <- file.path(plots_dir, names$legend)
    writeLines(integrationCoregulationLegendText(result, layout, preset, format, texts, pages, names$supplement), legend,
        useBytes = TRUE)
    checkWorkflowFigureFiles(c(files, legend, if (!is.null(supplement)) supplement$path), "the co- and anti-regulation export's files were not written")
    c(list(completed = TRUE, figure = basename(figure), tables = basename(files), legend = basename(legend)),
        if (!is.null(supplement)) list(supplement = basename(supplement$path)))
}

#' Save the figure with its source tables through the owner's action-output publication (as `integrationSaveResults()`):
#' staged under the project's scripts folder, journaled, then copied into `<results_dir>/coregulation/{plots,tables}`. The
#' options and the Cairo check run before the publication starts, so a refusal leaves nothing pending. The export is not added to
#' the analysis record.
#' @param manager The integration owner.
#' @param result `integrationCoregulation()`'s value.
#' @param paths `project_dirs$integration` (`results_dir`, `source_dir`).
#' @param preset,labels,format The figure's size, gene labels (`"gene"` or `"none"`) and file format (`"pdf"` or `"png"`).
#' @param model_reference The stored model's reference when the factor filter is on (it enters the identity).
#' @param cairo Whether Cairo graphics are available; an argument so that the refusal can be tested.
#' @param supplement Whether to write the additional multi-page pdf of the genes of the eight cells outside the centre (C).
#' @param max_pages The most pages of the supplement; more is refused before anything is written.
#' @param label_share The minimum share of labelled rows (B).
#' @return The display: `figure`, `tables`, `legend` (file names), and `supplement` when written, `plots_dir`, `tables_dir` and the `notice`.
#' @noRd
integrationCoregulationSave <- function(manager, result, paths, preset = "double", labels = "gene", format = "pdf", model_reference = NULL,
    texts = integrationCoregulationTexts(), cairo = capabilities("cairo"), measure = NULL, supplement = FALSE,
    max_pages = INTEGRATION_COREGULATION_SUPPLEMENT_MAX_PAGES, label_share = INTEGRATION_COREGULATION_LABEL_SHARE) {
    if (!is.list(result) || is.null(result$pairs) || is.null(result$settings)) {
        integrationGuiRefuse(texts[["cor_fig_refusal_result"]], "integration_coregulation_export")
    }
    integrationCoregulationCheckOptions(preset, labels, format, texts)
    if (identical(format, "pdf") && !isTRUE(cairo)) integrationGuiRefuse(texts[["cor_fig_refusal_cairo"]], "integration_coregulation_cairo")
    # a subset chosen by a model is identified by that model: without it a retrained model could replay an earlier export
    if (isTRUE(result$settings$filter$active) && is.null(model_reference$entity_id)) {
        integrationGuiRefuse(texts[["cor_fig_refusal_model"]], "integration_coregulation_export")
    }
    # the supplement's pages are laid out, and refused when too long or when a name is wider than a cell, before anything is created
    pages <- NULL
    if (isTRUE(supplement)) {
        if (!isTRUE(cairo) || !rlang::is_installed("Cairo")) integrationGuiRefuse(texts[["cor_fig_refusal_supplement_cairo"]], "integration_coregulation_cairo")
        pages <- integrationCoregulationPages(result, preset, "gene", texts, measure, max_pages, label_share)
    }
    destinations <- list(coregulation_plots_dir = file.path(paths$results_dir, "coregulation", "plots"),
        coregulation_tables_dir = file.path(paths$results_dir, "coregulation", "tables"))
    for (dir in destinations) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    identity <- integrationCoregulationExportIdentity(result, preset, labels, format, model_reference, label_share, isTRUE(supplement))
    display <- withWorkflowStateScope(manager, function() {
        if (is.null(manager$.context$experiment_paths) && is.character(paths$source_dir)) {
            manager$.context$experiment_paths <- list(source_dir = paths$source_dir)
        }
        publishWorkflowActionOutputs(manager, getWorkflowStateReference(manager), INTEGRATION_COREGULATION_LABEL, destinations,
            function(staging) withWorkflowShortStaging(staging, function(staged) integrationCoregulationWriteExport(result,
                staged$coregulation_plots_dir, staged$coregulation_tables_dir, preset, labels, format, model_reference, texts, cairo, measure, label_share, pages),
                "the co- and anti-regulation export could not be copied into the project's staging folder"),
            identity = identity)
    })
    c(display, list(plots_dir = destinations$coregulation_plots_dir, tables_dir = destinations$coregulation_tables_dir,
        notice = sprintf(texts[["cor_fig_saved"]], destinations$coregulation_plots_dir, destinations$coregulation_tables_dir)))
}
