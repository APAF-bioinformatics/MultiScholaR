# KIT-436 stage B: the shared synthetic fixture of the co-/anti-regulation view (also used by KIT-438 and KIT-439): two
# layers (transcriptomics `rna`, proteomics `protein`) of one comparison, with designed pairs at every key level, one
# case of every class, and cells whose both-called counts are the by-hand oracle 2 of KIT-436 D10 (8 higher in both, 2 lower
# in both, 3 RNA higher and protein lower, 1 RNA lower and protein higher). Synthetic; no data set is read.

K436_STATES <- list(
    uu = c("up", "up"), dd = c("down", "down"), ud = c("up", "down"), du = c("down", "up"),
    r_up = c("up", "none"), r_down = c("down", "none"), p_up = c("none", "up"), p_down = c("none", "down"), none = c("none", "none"))
K436_STATE_COUNTS <- c(uu = 8L, dd = 2L, ud = 3L, du = 1L, r_up = 3L, r_down = 2L, p_up = 2L, p_down = 1L, none = 10L)

#' The designed pairs: one row per paired gene (index 1 to 32 in the oracle's cells; 33 a pair whose protein has a synonym that
#' is another gene's name; 34 a pair not tested in protein), with the RNA's and the protein's states, log2 fold changes and
#' adjusted p-values.
k436Spec <- function() {
    states <- unlist(lapply(names(K436_STATE_COUNTS), function(kind) rep(kind, K436_STATE_COUNTS[[kind]])))
    spec <- data.frame(i = seq_along(states), kind = states, stringsAsFactors = FALSE)
    spec$rna_state <- vapply(spec$kind, function(kind) K436_STATES[[kind]][[1L]], "")
    spec$protein_state <- vapply(spec$kind, function(kind) K436_STATES[[kind]][[2L]], "")
    magnitude <- 0.5 + 0.1 * spec$i
    fold <- function(state, size, i) ifelse(state == "up", size, ifelse(state == "down", -size, 0.05 * ifelse(i %% 2L == 0L, 1, -1)))
    spec$rna_fc <- fold(spec$rna_state, magnitude, spec$i)
    spec$protein_fc <- fold(spec$protein_state, magnitude / 2, spec$i)
    spec$rna_padj <- ifelse(spec$rna_state == "none", 0.5, 0.001)
    spec$protein_padj <- ifelse(spec$protein_state == "none", 0.5, 0.002)
    extra <- data.frame(i = 33:34, kind = c("none", "none"), rna_state = "none", protein_state = "none", rna_fc = c(0.05, 0.05),
        protein_fc = c(-0.05, -0.05), rna_padj = c(0.5, 0.5), protein_padj = c(0.5, NA_real_), stringsAsFactors = FALSE)
    rbind(spec, extra)
}

#' The two layers' feature tables (all text columns, as the contract holds them) and designed identifiers.
k436Features <- function() {
    spec <- k436Spec()
    n <- nrow(spec)
    # RNA: id, display name (not the gene name), gene name (column SymbolX, as the manifest names it), locus tag, reference.
    rna <- data.frame(feature_id = sprintf("rna%03d", spec$i), SymbolX = sprintf("GENE%02d", spec$i), locus_tag = NA_character_,
        reference_accession_used = NA_character_, map_status = NA_character_, stringsAsFactors = FALSE)
    protein <- data.frame(feature_id = sprintf("Q%05d", spec$i), gene_names = tolower(sprintf("gene%02d SYN%02d", spec$i, spec$i)),
        group_gene_names = NA_character_, reference_accession_used = NA_character_, reference_gene = NA_character_,
        locus_tag = NA_character_, map_status = NA_character_, stringsAsFactors = FALSE)
    # level 1: the reference accession
    for (i in 1:2) {
        rna$SymbolX[[i]] <- sprintf("RG%02d", i)
        rna$reference_accession_used[[i]] <- sprintf("REF%02d", i)
        protein$gene_names[[i]] <- sprintf("PN%02d", i)
        protein$reference_accession_used[[i]] <- sprintf("REF%02d", i)
        protein$map_status[[i]] <- "mapped"
    }
    # level 2: the protein's primary name is the RNA feature id; the protein's locus tag is the RNA locus tag
    rna$feature_id[[3L]] <- "LT0003"
    protein$gene_names[[3L]] <- "LT0003 Q"
    rna$locus_tag[[4L]] <- "LT0004"
    protein$locus_tag[[4L]] <- "LT0004"
    protein$gene_names[[4L]] <- "PN04"
    # level 4: the protein's other name is the RNA gene name (case differs); the primary name matches nothing
    for (i in 31:32) protein$gene_names[[i]] <- sprintf("PRIM%02d gene%02d", i, i)
    # 33: a one-gene protein whose synonym is another gene's name while its primary name pairs
    rna$SymbolX[[33L]] <- "SYNP1"
    rna$feature_id[[33L]] <- "rnaSYNP1"
    protein$feature_id[[33L]] <- "QD1"
    protein$gene_names[[33L]] <- "SYNP1 OTHERG"
    protein$group_gene_names <- protein$gene_names
    protein$group_gene_names[is.na(protein$gene_names)] <- ""
    add_rna <- function(id, name, reference = NA_character_) data.frame(feature_id = id, SymbolX = name, locus_tag = NA_character_,
        reference_accession_used = reference, map_status = NA_character_, stringsAsFactors = FALSE)
    add_protein <- function(id, gene_names, group = gene_names, reference = NA_character_, status = NA_character_) data.frame(
        feature_id = id, gene_names = gene_names, group_gene_names = group, reference_accession_used = reference,
        reference_gene = NA_character_, locus_tag = NA_character_, map_status = status, stringsAsFactors = FALSE)
    rna <- rbind(rna,
        add_rna("rnaOTHERG", "OTHERG"),
        add_rna("rnaSGA", "SGA"), add_rna("rnaSGB", "SGB"),
        add_rna("rnaRX1", "RX1", "REFX"), add_rna("rnaRX2", "RX2", "REFX"),
        add_rna("rnaAMB", "AMB1"),
        add_rna("rnaALTA", "ALTA"), add_rna("rnaALTB", "ALTB"),
        add_rna("rnaSH1", "SHARED1"), add_rna("rnaSH2", "SHARED2"),
        add_rna("rnaSGC", "SGC"), add_rna("rnaSGD", "SGD"),
        add_rna("rnaDUP1", "DupName"), add_rna("rnaDUP2", "dupname"),
        add_rna("rnaLONE", "LONER"))
    protein <- rbind(protein,
        add_protein("QA1;QA2", "SGA", "SGA;SGB"),
        add_protein("QB1", "NOPE1", reference = "REFX", status = "mapped"),
        add_protein("QC1;QC2", "AMB1", "AMB1;ZZ9", status = "ambiguous_group"),
        add_protein("QE1", "NONE5 ALTA ALTB"),
        add_protein("QF1", "SHARED1"), add_protein("QF2", "SHARED1"), add_protein("QF3", "SHARED2"), add_protein("QF4", "NOTHING shared2"),
        add_protein("QG1;QG2", "SGC", "SGC;SGD"), add_protein("QG3", "SGC"),
        add_protein("QH1", "DUPNAME"),
        add_protein("QI1", NA_character_, ""),
        add_protein("QI2", "LONELY"))
    rna$display_name <- paste0("disp_", rna$feature_id)
    protein$display_name <- ifelse(is.na(protein$gene_names), protein$feature_id, sub(" .*$", "", protein$gene_names))
    protein$uniprot_accession <- sub("-[0-9]+$", "", sub(";.*$", "", protein$feature_id))
    list(rna = rna[c("feature_id", "display_name", "SymbolX", "locus_tag", "reference_accession_used", "map_status")],
        protein = protein[c("feature_id", "display_name", "uniprot_accession", "gene_names", "group_gene_names", "reference_accession_used",
            "reference_gene", "locus_tag", "map_status")], spec = spec)
}

#' The identifier of designed gene `i` in each layer.
k436RnaId <- function(i) ifelse(i == 3L, "LT0003", ifelse(i == 33L, "rnaSYNP1", sprintf("rna%03d", i)))
k436ProteinId <- function(i) ifelse(i == 33L, "QD1", sprintf("Q%05d", i))

k436Samples <- function() {
    data.frame(Run = paste0("s", 1:6), group = rep(c("A", "B"), each = 3L), tech_rep_group = paste0(rep(c("A", "B"), each = 3L), "_", 1:3),
        stringsAsFactors = FALSE)
}

#' One layer: the feature table, the DA table of the comparison and its block, built by the contract's own builder.
#' @param key `rna` or `protein`.
k436Layer <- function(key, features = k436Features(), model = NULL, comparison = list(name = "B_vs_A", expression = "groupB-groupA"),
    spec = features$spec) {
    table <- features[[key]]
    ids <- table$feature_id
    given <- data.frame(feature_id = ids, log2fc = 0.3, p_value = 0.01, p_adjusted_bh = 0.02, stringsAsFactors = FALSE)
    at <- match(if (identical(key, "rna")) k436RnaId(spec$i) else k436ProteinId(spec$i), ids)
    given$log2fc[at] <- spec[[paste0(key, "_fc")]]
    given$p_adjusted_bh[at] <- spec[[paste0(key, "_padj")]]
    given$p_value[at] <- ifelse(is.na(spec[[paste0(key, "_padj")]]), NA_real_, spec[[paste0(key, "_padj")]] / 2)
    id <- if (identical(key, "rna")) paste0(comparison$name, "=", comparison$expression) else comparison$expression
    if (is.null(model)) model <- list(model = if (identical(key, "rna")) "edgeR_QL" else "limma", formula = "~ 0 + group",
        treat_lfc = 0, treat_lfc_requested = 0, threshold = 0.05, significance_method = "bh", adjustment = "BH")
    view <- if (identical(key, "rna")) "transcriptomics" else "proteomics"
    item <- integrationInputDifferential(view, ids, list(list(id = id, name = comparison$name, expression = comparison$expression, table = given)),
        list(entity_id = strrep("c", 64), sha256 = strrep("d", 64), schema = "synthetic", state_entity_id = strrep("e", 64)), model,
        k436Samples(), "group", "tech_rep_group")
    list(omic = view, view = view, features = table, da = item$tables[[view]], block = item$block, manifest_sha256 = strrep("f", 64),
        name_column = if (identical(key, "rna")) "SymbolX")
}

#' The two layers of the fixture; `shuffle` permutes every table's rows.
k436CoregulationLayers <- function(shuffle = FALSE, seed = 436L) {
    features <- k436Features()
    layers <- list(rna = k436Layer("rna", features), protein = k436Layer("protein", features))
    if (shuffle) {
        withr::with_seed(seed, {
            for (key in names(layers)) {
                layers[[key]]$features <- layers[[key]]$features[sample(nrow(layers[[key]]$features)), , drop = FALSE]
                layers[[key]]$da <- layers[[key]]$da[sample(nrow(layers[[key]]$da)), , drop = FALSE]
            }
        })
    }
    layers
}

#' A model for the factor filter in the shape `integrationCoregulationModel()` returns and the product's tables have (each data
#' set's weights as `feature_id` plus one column per factor): one factor `Factor1`; the RNA's top five by absolute weight are
#' rna001..rna005 (the weights alternate in sign), the protein's Q00011..Q00015 (all positive); every other feature 0.1.
#' @param current Whether the model was trained on the current import.
#' @param views The data sets the model holds.
k436CoregulationModel <- function(layers = k436CoregulationLayers(), current = TRUE, views = c("transcriptomics", "proteomics")) {
    weights <- function(layer, top, sign) {
        w <- rep(0.1, nrow(layer$features))
        w[match(top, layer$features$feature_id)] <- seq(10, length.out = length(top), by = -1) * sign
        data.frame(feature_id = layer$features$feature_id, Factor1 = w, Factor2 = rev(w), stringsAsFactors = FALSE)
    }
    all <- list(transcriptomics = weights(layers$rna, k436RnaId(1:10), rep(c(1, -1), 5L)),
        proteomics = weights(layers$protein, k436ProteinId(11:20), 1))
    list(current = current, weights = all[views])
}

#' Write the fixture's two layers as integration inputs and import them; returns the owner and the folders.
k436CoregulationImport <- function(root, layers = k436CoregulationLayers(), env = parent.frame()) {
    dirs <- character()
    for (key in names(layers)) {
        layer <- layers[[key]]
        ids <- layer$features$feature_id
        values <- matrix(seq_len(length(ids) * 6L) / 10, length(ids), 6L)
        matrix <- data.frame(feature_id = ids, stats::setNames(as.data.frame(values), paste0("s", 1:6)), check.names = FALSE,
            stringsAsFactors = FALSE)
        manifest <- list(omic_type = layer$omic, workflow = "TEST", matrix_role = "normalised", scale = "log2", correction = NULL,
            source_state = c(list(name = "kit436"), if (!is.null(layer$name_column)) list(annotation_id_column = layer$name_column)),
            sample_id_column = "Run", group_column = "group", technical_replicate_column = "tech_rep_group",
            biological_sample_column = "tech_rep_group")
        differential <- list(block = layer$block, tables = stats::setNames(list(layer$da), layer$view))
        dir <- file.path(root, "integration", layer$omic)
        writeIntegrationInput(dir, manifest, k436Samples(), stats::setNames(list(matrix), layer$view),
            stats::setNames(list(layer$features), layer$view), now = as.POSIXct("2026-12-16 10:00:00", tz = "UTC"), differential = differential)
        dirs <- c(dirs, dir)
    }
    manager <- newIntegrationStateOwner(file.path(root, "project"))
    withr::defer(closeWorkflowStateOwner(manager), envir = env)
    importIntegrationInputs(manager, dirs)
    list(manager = manager, dirs = dirs)
}
