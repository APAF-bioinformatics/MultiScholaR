# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-438 (stage C of KIT-436): the integration workflow's co- and anti-regulation tab. It draws what
# `integrationCoregulation()` (R/utils_integration_coregulation.R) returns for one comparison as an interactive glyph grid
# (plotly), with a summary block, a search, a details panel and a linked table. It computes nothing statistical: every
# number is stage B's. The tab exists only with the option `MultiScholaR.coregulation_view` (default off), as
# `referenceMappingEnabled()` gates the reference mapping. Recorded divergence from conventions/R-shiny.md (module function
# names, fluidRow, no bslib): the integration tabs' existing pattern is kept, under the existing-code rule of conventions/R.md.

# Drawn pairs: up to the SVG limit the grid is an ordinary scatter trace (and whenever the browser has no WebGL context); above
# it, with a WebGL context, a `scattergl` trace up to the WebGL limit (KIT-436 D9). KIT-438's L0 ladders measured both limits on
# a runner (2,000 SVG pairs 0.73 s, 20,000 WebGL pairs 1.9 s, against the 5 s rule).
INTEGRATION_COREGULATION_SVG_LIMIT <- 2000L
INTEGRATION_COREGULATION_WEBGL_LIMIT <- 20000L
# Glyphs per row of a cell; the vertical distance of two glyph rows; the glyph rows visible before panning.
INTEGRATION_COREGULATION_PER_ROW <- 20L
# KIT-438 grid follow-up (VAL-1053): a cell is as wide as its glyph row needs (at least this many columns), and as high as its
# glyph rows (pixels per glyph row, per header line, between grid rows; the figure's own height follows).
INTEGRATION_COREGULATION_MIN_PER_ROW <- 5L
INTEGRATION_COREGULATION_ROW_PX <- 44
INTEGRATION_COREGULATION_HEADER_LINE_PX <- 14
INTEGRATION_COREGULATION_HEADER_WRAP <- 42L
INTEGRATION_COREGULATION_GAP_PX <- 22
INTEGRATION_COREGULATION_LABEL_WRAP <- 16L
INTEGRATION_COREGULATION_LABEL_CHAR_PX <- 7
INTEGRATION_COREGULATION_PITCH <- 2.4
INTEGRATION_COREGULATION_VISIBLE_ROWS <- 8L
# Matching glyphs outlined at most; rows the keyboard route's choice lists at most.
INTEGRATION_COREGULATION_MARK_LIMIT <- 500L
INTEGRATION_COREGULATION_PICK_LIMIT <- 5000L
INTEGRATION_COREGULATION_CENTRE <- "rna_none_protein_none"
# KIT-438 restyle: the figure's panel is the white rounded container of the differential analysis volcano (mod_omic_da_panels.R,
# `volcano_glimma_container`); its plot text is the app's sans-serif at the ggplot theme_bw colours (panel border grey20).
INTEGRATION_COREGULATION_PANEL_STYLE <- "background-color: white; border-radius: 8px; padding: 10px; max-width: 100%; overflow: auto;"
INTEGRATION_COREGULATION_FONT <- "Helvetica Neue, Helvetica, Arial, sans-serif"
INTEGRATION_COREGULATION_INK <- "#333333"
# Whether the settings take effect on the Apply button instead of on every change. KIT-438 L0 step 6 measured the call at the
# design size (median 0.212 s, under the 2 s rule), so the settings take effect at once; TRUE would give the Apply button.
INTEGRATION_COREGULATION_APPLY <- FALSE

#' Whether the co- and anti-regulation tab is offered (default off; the pattern of `referenceMappingEnabled()`).
#' @return One logical.
#' @noRd
integrationCoregulationViewEnabled <- function() isTRUE(getOption("MultiScholaR.coregulation_view", FALSE))

#' Whether the settings take effect on Apply (see `INTEGRATION_COREGULATION_APPLY`).
#' @noRd
integrationCoregulationApplyMode <- function() isTRUE(INTEGRATION_COREGULATION_APPLY)

# ---------------------------------------------------------------------------------------------------------------
# The drawing: layout of the glyphs and the figure (plain functions; no browser needed).
# ---------------------------------------------------------------------------------------------------------------

#' The colour scale of D7 as plotly takes it: `rev(RColorBrewer::brewer.pal(11, "RdBu"))` over the unit interval (it maps to
#' `[-L, L]` through `cmin` and `cmax`).
#' @return A list of `list(position, colour)`.
#' @noRd
integrationCoregulationColourscale <- function() {
    colours <- rev(RColorBrewer::brewer.pal(11L, "RdBu"))
    lapply(seq_along(colours), function(i) list((i - 1) / (length(colours) - 1), colours[[i]]))
}

#' The drawing path for a number of drawn pairs: SVG up to its limit and whenever the browser has no WebGL context, else WebGL.
#' @param n Pairs to draw.
#' @param webgl Whether the browser has a WebGL context.
#' @return `list(path, limit)`.
#' @noRd
integrationCoregulationPath <- function(n, webgl = FALSE) {
    if (isTRUE(webgl) && n > INTEGRATION_COREGULATION_SVG_LIMIT) {
        list(path = "webgl", limit = INTEGRATION_COREGULATION_WEBGL_LIMIT)
    } else {
        list(path = "svg", limit = INTEGRATION_COREGULATION_SVG_LIMIT)
    }
}

#' How many pairs of each cell are drawn within a limit: all, or the largest cap that keeps the total within it (the
#' lowest-ranked pairs of the largest cells are left undrawn), with any remainder given to the largest cells one each.
#' @param sizes Pairs per cell.
#' @param limit Pairs drawn at most.
#' @return Integer vector, as long as `sizes`.
#' @noRd
integrationCoregulationDrawn <- function(sizes, limit) {
    sizes <- as.integer(sizes)
    if (sum(sizes) <= limit) return(sizes)
    low <- 0L
    high <- max(sizes)
    while (low < high) {
        middle <- (low + high + 1L) %/% 2L
        if (sum(pmin(sizes, middle)) <= limit) low <- middle else high <- middle - 1L
    }
    drawn <- pmin(sizes, low)
    spare <- limit - sum(drawn)
    if (spare > 0L) {
        open <- which(sizes > drawn)
        take <- utils::head(open[order(-sizes[open], method = "radix")], spare)
        drawn[take] <- drawn[take] + 1L
    }
    as.integer(drawn)
}

#' Where each tested pair's glyph is drawn: its cell, and its place in the cell by stage B's rank (20 glyphs to a row).
#' @param result `integrationCoregulation()`'s value.
#' @param webgl Whether the browser has a WebGL context.
#' @param centre_open Whether the centre cell (no evidence in either data set) is drawn; collapsed to its count otherwise.
#' @param per_row Glyphs per row.
#' @return `list(path, limit, glyphs, cells, colour_limit)`: `glyphs` one row per drawn pair (`pair_id`, `cell`, `position`,
#'   `row`, `col`, `x`, `y_centre`, `y_rna`, `y_protein` and the pair's values); `cells` one row per cell (`cell`, `row`,
#'   `column`, `total`, `drawn`, `collapsed`).
#' @noRd
integrationCoregulationLayoutOf <- function(result, webgl = FALSE, centre_open = FALSE, per_row = NULL) {
    cells <- integrationCoregulationCells()
    pairs <- result$pairs
    shown <- pairs[pairs$tested & pairs$kept, , drop = FALSE]
    shown <- shown[order(shown$cell, shown$rank, method = "radix"), , drop = FALSE]
    total <- unname(vapply(cells$cell, function(cell) sum(shown$cell == cell), integer(1)))
    collapsed <- cells$cell == INTEGRATION_COREGULATION_CENTRE & !isTRUE(centre_open)
    candidates <- ifelse(collapsed, 0L, total)
    path <- integrationCoregulationPath(sum(candidates), webgl)
    drawn <- integrationCoregulationDrawn(candidates, path$limit)
    # Glyphs per row: as many as the fullest cell draws, between the minimum and 20 (a cell of 5 genes spans its width).
    if (is.null(per_row)) per_row <- max(INTEGRATION_COREGULATION_MIN_PER_ROW, min(INTEGRATION_COREGULATION_PER_ROW, max(drawn, 0L)))
    position <- if (nrow(shown)) as.integer(stats::ave(seq_len(nrow(shown)), shown$cell, FUN = seq_along)) else integer()
    keep <- position <= drawn[match(shown$cell, cells$cell)]
    columns <- c("pair_id", "gene_key", "cell", "rna_id", "rna_name", "protein_id", "protein_names", "rna_log2fc", "protein_log2fc",
        "rna_padj", "protein_padj", "rna_called", "protein_called")
    glyphs <- shown[keep, columns, drop = FALSE]
    position <- position[keep]
    glyphs$position <- position
    glyphs$row <- (position - 1L) %/% per_row + 1L
    glyphs$col <- (position - 1L) %% per_row + 1L
    glyphs$x <- as.numeric(glyphs$col)
    glyphs$y_centre <- -(glyphs$row - 1L) * INTEGRATION_COREGULATION_PITCH
    glyphs$y_rna <- glyphs$y_centre + 0.5
    glyphs$y_protein <- glyphs$y_centre - 0.5
    rownames(glyphs) <- NULL
    summary <- data.frame(cell = cells$cell, row = cells$row, column = cells$column, total = total,
        drawn = unname(vapply(cells$cell, function(cell) sum(glyphs$cell == cell), integer(1))), collapsed = collapsed, stringsAsFactors = FALSE)
    summary$rows <- as.integer(ceiling(summary$drawn / per_row))
    list(path = path$path, limit = path$limit, glyphs = glyphs, cells = summary, colour_limit = result$settings$colour_limit,
        per_row = per_row)
}

#' The hover text of each glyph (stage B's numbers, three significant digits).
#' @noRd
integrationCoregulationHover <- function(glyphs, texts = integrationGuiTexts()) {
    number <- function(x) ifelse(is.na(x), "NA", formatC(x, digits = 3L, format = "g"))
    text <- function(x) htmltools::htmlEscape(as.character(x))
    sprintf(texts[["cor_view_hover"]], text(glyphs$gene_key), text(glyphs$rna_id), number(glyphs$rna_log2fc), number(glyphs$rna_padj),
        text(glyphs$protein_id), number(glyphs$protein_log2fc), number(glyphs$protein_padj))
}

#' The header of a grid cell: the stage B header with the number of genes, and what is not drawn.
#' @noRd
integrationCoregulationCellHeader <- function(cells, i, texts) {
    header <- sprintf(texts[["cor_view_header_total"]], texts[[paste0("cor_cell_", cells$cell[[i]])]], cells$total[[i]])
    if (isTRUE(cells$collapsed[[i]])) {
        header <- c(header, sprintf(texts[["cor_view_centre_collapsed"]], cells$total[[i]]))
    } else if (cells$drawn[[i]] < cells$total[[i]]) {
        header <- c(header, sprintf(texts[["cor_view_header_cap"]], cells$drawn[[i]], cells$total[[i]], cells$total[[i]]))
    }
    # Each sentence is wrapped to the cell's width, so a header never runs into the next cell's (VAL-1053).
    paste(unlist(lapply(header, strwrap, width = INTEGRATION_COREGULATION_HEADER_WRAP)), collapse = "<br>")
}

#' The grid as a plotly figure: nine sub-plots in D5's arrangement, two markers per drawn pair (RNA above, protein below),
#' circle where the layer is called and square where it is not, the fill the fold change clamped to `[-L, L]` on the shared
#' scale, a dark outline; the horizontal range fixed, vertical pan within a cell.
#' @param layout `integrationCoregulationLayoutOf()`'s value.
#' @param result `integrationCoregulation()`'s value.
#' @param texts The strings.
#' @param source The plotly source id (the namespaced output id; the click is read with it).
#' @param marks Shapes that outline glyphs (`integrationCoregulationMarkShapes()$shapes`).
#' @return A plotly object.
#' @noRd
integrationCoregulationFigure <- function(layout, result, texts = integrationGuiTexts(), source = "A", marks = list()) {
    limit <- layout$colour_limit
    cells <- layout$cells
    glyphs <- layout$glyphs
    glyphs$hover <- integrationCoregulationHover(glyphs, texts)
    type <- if (identical(layout$path, "webgl")) "scattergl" else "scatter"
    colourscale <- integrationCoregulationColourscale()
    number <- function(x) format(x, digits = 6L, trim = TRUE)
    colourbar <- list(title = list(text = paste0(texts[["cor_view_colour_title"]], "<br>&nbsp;"), side = "top"), tickvals = c(-limit, 0, limit),
        ticktext = c(sprintf(texts[["cor_view_colour_low"]], paste0("-", number(limit))), "0",
            sprintf(texts[["cor_view_colour_high"]], number(limit))), thickness = 12, len = 0.5, x = 1.02, y = 0.5, yanchor = "middle", outlinewidth = 0)
    suffix <- function(index) if (index == 1L) "" else as.character(index)
    index_of <- (cells$row - 1L) * 3L + cells$column
    plot <- plotly::plot_ly(source = source)
    first <- TRUE
    for (i in seq_len(nrow(cells))) {
        g <- glyphs[glyphs$cell == cells$cell[[i]], , drop = FALSE]
        if (!nrow(g)) next
        for (layer in c("rna", "protein")) {
            marker <- list(symbol = ifelse(g[[paste0(layer, "_called")]], "circle", "square"), size = 9,
                color = pmin(pmax(g[[paste0(layer, "_log2fc")]], -limit), limit), cmin = -limit, cmax = limit,
                colorscale = colourscale, showscale = first, line = list(color = "#262626", width = 1))
            if (first) marker$colorbar <- colourbar
            plot <- plotly::add_trace(plot, type = type, mode = "markers", x = g$x, y = g[[paste0("y_", layer)]],
                xaxis = paste0("x", suffix(index_of[[i]])), yaxis = paste0("y", suffix(index_of[[i]])), customdata = g$pair_id,
                text = g$hover, hoverinfo = "text", showlegend = FALSE, name = texts[[paste0("cor_layer_", layer)]], marker = marker)
            first <- FALSE
        }
    }
    # Geometry in pixels (VAL-1053): a grid row is as high as its fullest cell's glyph rows (at most the rows visible before panning),
    # plus the lines of its headers; the figure's height follows, so there are no fixed large empty boxes and no cell outlines.
    margin <- list(l = 80, r = 110, t = 50, b = 10)
    gap_x <- 0.04
    width <- (1 - 2 * gap_x) / 3
    header_lines <- vapply(seq_len(nrow(cells)), function(i)
        lengths(regmatches(integrationCoregulationCellHeader(cells, i, texts), gregexpr("<br>", integrationCoregulationCellHeader(cells, i, texts),
            fixed = TRUE))) + 1L, integer(1))
    visible <- vapply(1:3, function(row) max(1L, min(INTEGRATION_COREGULATION_VISIBLE_ROWS, max(cells$rows[cells$row == row]))), integer(1))
    head_px <- vapply(1:3, function(row) max(header_lines[cells$row == row]) * INTEGRATION_COREGULATION_HEADER_LINE_PX + 6, numeric(1))
    # The row's label is wrapped and written along the row: the block is at least as high as its longest line.
    layout_cells <- integrationCoregulationCells()
    row_labels <- vapply(1:3, function(row) paste(strwrap(texts[[paste0("cor_row_protein_", layout_cells$protein[layout_cells$row == row][[1L]])]],
        width = INTEGRATION_COREGULATION_LABEL_WRAP), collapse = "<br>"), "")
    label_px <- vapply(strsplit(row_labels, "<br>", fixed = TRUE), function(x) max(nchar(x)), 1L) * INTEGRATION_COREGULATION_LABEL_CHAR_PX
    cell_px <- pmax(visible * INTEGRATION_COREGULATION_ROW_PX, label_px - head_px)
    block_px <- head_px + cell_px
    total_px <- sum(block_px) + 2 * INTEGRATION_COREGULATION_GAP_PX
    top <- 1.5
    axes <- list()
    annotations <- list()
    for (i in seq_len(nrow(cells))) {
        index <- index_of[[i]]
        row <- cells$row[[i]]
        x0 <- (cells$column[[i]] - 1L) * (width + gap_x)
        above <- sum(block_px[seq_len(row - 1L)]) + (row - 1L) * INTEGRATION_COREGULATION_GAP_PX
        y_head <- 1 - above / total_px
        y1 <- 1 - (above + head_px[[row]]) / total_px
        axes[[paste0("xaxis", suffix(index))]] <- list(domain = c(x0, x0 + width), anchor = paste0("y", suffix(index)),
            range = c(0.5, layout$per_row + 0.5), fixedrange = TRUE, showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE,
            ticks = "", showline = FALSE)
        axes[[paste0("yaxis", suffix(index))]] <- list(domain = c(y1 - cell_px[[row]] / total_px, y1), anchor = paste0("x", suffix(index)),
            range = c(top - visible[[row]] * INTEGRATION_COREGULATION_PITCH, top), fixedrange = FALSE,
            showgrid = FALSE, zeroline = FALSE, showticklabels = FALSE, ticks = "", showline = FALSE)
        annotations[[length(annotations) + 1L]] <- list(text = integrationCoregulationCellHeader(cells, i, texts), xref = "paper",
            yref = "paper", x = x0, y = y1, xanchor = "left", yanchor = "bottom", showarrow = FALSE, align = "left",
            font = list(size = 11, color = INTEGRATION_COREGULATION_INK))
    }
    for (column in 1:3) {
        state <- layout_cells$rna[layout_cells$column == column][[1L]]
        annotations[[length(annotations) + 1L]] <- list(text = texts[[paste0("cor_col_rna_", state)]], xref = "paper", yref = "paper",
            x = (column - 1L) * (width + gap_x) + width / 2, y = 1 + 4 / total_px, xanchor = "center", yanchor = "bottom", showarrow = FALSE,
            font = list(size = 12, color = INTEGRATION_COREGULATION_INK))
    }
    for (row in 1:3) {
        above <- sum(block_px[seq_len(row - 1L)]) + (row - 1L) * INTEGRATION_COREGULATION_GAP_PX
        annotations[[length(annotations) + 1L]] <- list(text = row_labels[[row]], xref = "paper",
            yref = "paper", x = -0.015, y = 1 - (above + head_px[[row]] + cell_px[[row]] / 2) / total_px, xanchor = "right", yanchor = "middle",
            textangle = -90, showarrow = FALSE,
            font = list(size = 12, color = INTEGRATION_COREGULATION_INK))
    }
    plot <- do.call(plotly::layout, c(list(plot), axes, list(annotations = annotations, shapes = marks, dragmode = "pan",
        showlegend = FALSE, hovermode = "closest", margin = margin, height = ceiling(total_px + margin$t + margin$b),
        font = list(family = INTEGRATION_COREGULATION_FONT, size = 12, color = INTEGRATION_COREGULATION_INK),
        paper_bgcolor = "white", plot_bgcolor = "white",
        hoverlabel = list(bgcolor = "white", bordercolor = INTEGRATION_COREGULATION_INK, align = "left",
            font = list(family = INTEGRATION_COREGULATION_FONT, size = 12, color = INTEGRATION_COREGULATION_INK)))))
    plot <- plotly::config(plot, displaylogo = FALSE, modeBarButtonsToRemove = list("select2d", "lasso2d"))
    plotly::event_register(plot, "plotly_click")
}

#' Shapes that outline glyphs on the grid: the selected pair (heavy, orange) and the pairs a search matches (at most
#' `limit`, dark), in the axes of their cells. Pairs that are not drawn are not outlined.
#' @param layout `integrationCoregulationLayoutOf()`'s value, or NULL.
#' @param selected The selected row's id, or NULL.
#' @param matched Pair ids a search matches.
#' @param limit Matches outlined at most.
#' @return `list(shapes, n_matched, n_outlined)`.
#' @noRd
integrationCoregulationMarkShapes <- function(layout, selected = NULL, matched = character(), limit = INTEGRATION_COREGULATION_MARK_LIMIT) {
    none <- list(shapes = list(), n_matched = length(matched), n_outlined = 0L)
    if (is.null(layout) || !nrow(layout$glyphs)) return(none)
    glyphs <- layout$glyphs
    index_of <- (layout$cells$row - 1L) * 3L + layout$cells$column
    shape <- function(g, colour, width) {
        axis <- index_of[match(g$cell, layout$cells$cell)]
        suffix <- ifelse(axis == 1L, "", as.character(axis))
        lapply(seq_len(nrow(g)), function(k) list(type = "rect", xref = paste0("x", suffix[[k]]), yref = paste0("y", suffix[[k]]),
            x0 = g$x[[k]] - 0.5, x1 = g$x[[k]] + 0.5, y0 = g$y_centre[[k]] - 1.2, y1 = g$y_centre[[k]] + 1.2,
            line = list(color = colour, width = width), fillcolor = "rgba(0,0,0,0)", layer = "above"))
    }
    hits <- glyphs[glyphs$pair_id %in% matched, , drop = FALSE]
    hits <- hits[seq_len(min(nrow(hits), limit)), , drop = FALSE]
    chosen <- if (is.null(selected)) glyphs[0L, , drop = FALSE] else glyphs[glyphs$pair_id %in% selected, , drop = FALSE]
    list(shapes = c(shape(hits, "#262626", 2), shape(chosen, "#ff7f00", 4)), n_matched = length(matched), n_outlined = nrow(hits))
}

# ---------------------------------------------------------------------------------------------------------------
# The table, the search, the details and the summary.
# ---------------------------------------------------------------------------------------------------------------

#' The linked table: one row per paired gene (tested or not), then one row per feature that is not paired, with the class of
#' each as its words. `id` is the row's key (the pair id, or `feature:<layer>:<identifier>`); `search` the lower-case text the
#' search looks in (pairs: gene key, RNA id and name, protein group and gene names; features: identifier, display name and the
#' layer's gene-name column).
#' @param result `integrationCoregulation()`'s value.
#' @param layers `integrationCoregulationLayers()`'s value (for the gene-name column of the unpaired features).
#' @param texts The strings.
#' @return `list(display, id, search)`.
#' @noRd
integrationCoregulationTable <- function(result, layers, texts = integrationGuiTexts()) {
    pairs <- result$pairs
    features <- result$features
    features <- features[features$class != "paired", , drop = FALSE]
    cell_word <- ifelse(is.na(pairs$cell), texts[["cor_view_cell_not_tested"]],
        unname(texts[paste0("cor_cell_", ifelse(is.na(pairs$cell), "rna_none_protein_none", pairs$cell), recycle0 = TRUE)]))
    number <- function(x) signif(as.numeric(x), 3L)
    names_of <- function(key) {
        layer <- layers[[key]]
        column <- layer$name_column
        if (is.character(column) && length(column) == 1L && !is.na(column) && column %in% names(layer$features)) {
            as.character(layer$features[[column]])[match(features$feature_id, layer$features$feature_id)]
        } else {
            rep(NA_character_, nrow(features))
        }
    }
    is_rna <- features$layer == "rna"
    feature_name <- ifelse(is_rna, names_of("rna"), names_of("protein"))
    na_chr <- rep(NA_character_, nrow(features))
    display <- rbind(
        data.frame(gene = pairs$gene_key, kind = cell_word, rna_id = pairs$rna_id, rna_fc = number(pairs$rna_log2fc),
            rna_padj = number(pairs$rna_padj), protein_id = pairs$protein_id, protein_fc = number(pairs$protein_log2fc),
            protein_padj = number(pairs$protein_padj), stringsAsFactors = FALSE),
        data.frame(gene = features$display_name, kind = unname(texts[paste0("cor_class_", features$class, recycle0 = TRUE)]),
            rna_id = ifelse(is_rna, features$feature_id, na_chr), rna_fc = ifelse(is_rna, number(features$log2fc), NA_real_),
            rna_padj = ifelse(is_rna, number(features$padj), NA_real_), protein_id = ifelse(!is_rna, features$feature_id, na_chr),
            protein_fc = ifelse(!is_rna, number(features$log2fc), NA_real_),
            protein_padj = ifelse(!is_rna, number(features$padj), NA_real_), stringsAsFactors = FALSE))
    id <- c(pairs$pair_id, paste("feature", features$layer, features$feature_id, sep = ":", recycle0 = TRUE))
    text <- function(...) tolower(do.call(paste, c(lapply(list(...), function(x) ifelse(is.na(x), "", as.character(x))), sep = "\x1f")))
    search <- c(text(pairs$gene_key, pairs$rna_id, pairs$rna_name, pairs$protein_id, pairs$protein_names),
        text(features$feature_id, features$display_name, feature_name))
    names(display) <- unname(texts[c("cor_view_col_gene", "cor_view_col_kind", "cor_view_col_rna_id", "cor_view_col_rna_fc",
        "cor_view_col_rna_padj", "cor_view_col_protein_id", "cor_view_col_protein_fc", "cor_view_col_protein_padj")])
    list(display = display, id = id, search = search)
}

#' The rows a search matches: plain text, case-insensitive, never a regular expression.
#' @param table `integrationCoregulationTable()`'s value.
#' @param query The text typed.
#' @return NULL when nothing is typed, else the matching row positions (possibly none).
#' @noRd
integrationCoregulationSearch <- function(table, query) {
    query <- tolower(trimws(if (is.character(query) && length(query) == 1L && !is.na(query)) query else ""))
    if (!nzchar(query)) return(NULL)
    which(grepl(query, table$search, fixed = TRUE))
}

#' The details of one row of the table, in plain words (for a pair; for an unpaired feature its class and numbers).
#' @param result `integrationCoregulation()`'s value.
#' @param id A pair id or a `feature:` row id.
#' @param texts The strings.
#' @return A data frame `field`, `value`, or NULL when the id is unknown.
#' @noRd
integrationCoregulationDetails <- function(result, id, texts = integrationGuiTexts()) {
    layer_name <- function(key) texts[[paste0("cor_layer_", key)]]
    called <- function(tested, direction) {
        if (!isTRUE(tested)) return(texts[["cor_view_called_not_tested"]])
        if (identical(direction, "up")) texts[["cor_view_called_up"]] else if (identical(direction, "down")) texts[["cor_view_called_down"]] else
            texts[["cor_view_called_no"]]
    }
    number <- function(x) if (is.na(x)) "NA" else format(signif(x, 4L), trim = TRUE)
    if (startsWith(id, "feature:")) {
        parts <- strsplit(id, ":", fixed = TRUE)[[1L]]
        features <- result$features
        row <- features[features$layer == parts[[2L]] & features$feature_id == paste(parts[-(1:2)], collapse = ":"), , drop = FALSE]
        if (!nrow(row)) return(NULL)
        key <- row$layer[[1L]]
        return(data.frame(field = c(texts[["cor_view_field_dataset"]], texts[["cor_view_field_gene"]], texts[["cor_view_field_class"]],
            sprintf(texts[["cor_view_field_fc"]], layer_name(key)), sprintf(texts[["cor_view_field_padj"]], layer_name(key)),
            sprintf(texts[["cor_view_field_called"]], layer_name(key))), value = c(layer_name(key), paste(row$display_name, row$feature_id),
            texts[[paste0("cor_class_", row$class)]], number(row$log2fc), number(row$padj), called(row$tested, row$direction)),
            stringsAsFactors = FALSE))
    }
    p <- result$pairs[result$pairs$pair_id == id, , drop = FALSE]
    if (!nrow(p)) return(NULL)
    settings <- result$settings
    fields <- list()
    add <- function(field, value) fields[[length(fields) + 1L]] <<- c(field, value)
    add(texts[["cor_view_field_gene"]], p$gene_key)
    add(texts[["cor_view_field_match"]], texts[[paste0("cor_view_level_", p$level)]])
    add(texts[["cor_view_field_cell"]], if (is.na(p$cell)) texts[["cor_view_cell_not_tested"]] else texts[[paste0("cor_cell_", p$cell)]])
    add(texts[["cor_view_field_rna"]], paste(p$rna_id, p$rna_name))
    add(texts[["cor_view_field_protein"]], p$protein_id)
    add(texts[["cor_view_field_members"]], paste(strsplit(p$protein_id, ";", fixed = TRUE)[[1L]], collapse = ", "))
    add(texts[["cor_view_field_protein_genes"]], p$protein_names)
    for (key in c("rna", "protein")) {
        name <- layer_name(key)
        add(sprintf(texts[["cor_view_field_fc"]], name), number(p[[paste0(key, "_log2fc")]]))
        add(sprintf(texts[["cor_view_field_p"]], name), number(p[[paste0(key, "_p")]]))
        add(sprintf(texts[["cor_view_field_padj"]], name), number(p[[paste0(key, "_padj")]]))
        add(sprintf(texts[["cor_view_field_called"]], name), called(p[[paste0(key, "_tested")]], p[[paste0(key, "_direction")]]))
        add(sprintf(texts[["cor_view_field_test"]], name), as.character(settings$layers[[key]]$model$model %||% NA_character_))
        add(sprintf(texts[["cor_view_field_min_change"]], name), number(settings$layers[[key]]$tau))
        if (isTRUE(settings$filter$active)) {
            add(sprintf(texts[["cor_view_field_weight"]], name, settings$filter$factor), number(p[[paste0(key, "_weight")]]))
        }
    }
    data.frame(field = vapply(fields, `[[`, "", 1L), value = vapply(fields, `[[`, "", 2L), stringsAsFactors = FALSE)
}

#' The summary block: the direction caption, the counts per data set, the correlation and agreement sentences, the notices
#' (information, not refusals) and, with the factor filter on, the subset's own sentences; the caveats sit in a help disclosure.
#' @param result `integrationCoregulation()`'s value.
#' @param texts The strings.
#' @return A shiny tag list.
#' @noRd
integrationCoregulationSummaryUi <- function(result, texts = integrationGuiTexts()) {
    sentences <- integrationCoregulationSentences(result, texts)
    limit <- format(result$settings$colour_limit, digits = 6L, trim = TRUE)
    classes <- result$counts$classes
    labels <- unique(classes$class)
    count <- function(layer, class) classes$n[classes$layer == layer & classes$class == class]
    class_table <- shiny::tags$table(class = "table table-condensed",
        shiny::tags$thead(shiny::tags$tr(shiny::tags$th(texts[["cor_view_col_class"]]), shiny::tags$th(texts[["cor_layer_rna"]]),
            shiny::tags$th(texts[["cor_layer_protein"]]))),
        shiny::tags$tbody(lapply(labels, function(class) shiny::tags$tr(shiny::tags$td(texts[[paste0("cor_class_", class)]]),
            shiny::tags$td(count("rna", class)), shiny::tags$td(count("protein", class))))))
    not_tested <- result$counts$not_tested
    subset <- NULL
    if (isTRUE(result$settings$filter$active)) {
        inner <- result
        inner$summary <- result$summary$subset
        inner$summary$subset <- result$summary$subset
        own <- integrationCoregulationSentences(inner, texts)
        subset <- shiny::div(class = "alert alert-secondary", shiny::h5(texts[["cor_view_subset_heading"]]),
            shiny::p(sentences[["subset"]]), shiny::p(own[["correlation"]]), shiny::p(own[["agreement_counts"]]),
            shiny::p(own[["agreement"]]), shiny::p(own[["sign"]]), shiny::p(sentences[["weight_sign"]]),
            shiny::p(sentences[["filter_limit"]]))
    }
    caveats <- texts[c("cor_caveat_fdr", "cor_caveat_independence", "cor_caveat_shared_samples", "cor_caveat_attenuation",
        "cor_caveat_selection", "cor_caveat_not_random", "cor_caveat_power", "cor_caveat_mechanism", "cor_differs_from_results")]
    shiny::tagList(
        shiny::h4(texts[["cor_view_summary_heading"]]),
        shiny::p(sentences[["caption"]]),
        shiny::p(sprintf(texts[["cor_colour_limit"]], limit, limit)),
        shiny::p(sprintf(texts[["cor_clamped"]], sum(result$counts$clamped))),
        shiny::h5(texts[["cor_view_classes_heading"]]),
        class_table,
        shiny::p(sprintf(texts[["cor_not_tested"]], texts[["cor_layer_rna"]], as.integer(not_tested[["rna"]]))),
        shiny::p(sprintf(texts[["cor_not_tested"]], texts[["cor_layer_protein"]], as.integer(not_tested[["protein"]]))),
        shiny::p(sentences[["correlation"]]), shiny::p(sentences[["agreement_counts"]]), shiny::p(sentences[["agreement"]]),
        shiny::p(sentences[["sign"]]),
        lapply(result$notices, function(notice) shiny::div(class = "alert alert-info", notice$text)),
        subset,
        shiny::tags$details(shiny::tags$summary(texts[["cor_view_help_heading"]]), shiny::p(texts[["cor_colour_note"]]),
            lapply(unname(caveats), shiny::p)))
}

# ---------------------------------------------------------------------------------------------------------------
# The Results tab's pointer (section 8a).
# ---------------------------------------------------------------------------------------------------------------

#' Whether the view can show something for the import: the gate is on, both omics carry a current differential analysis and
#' share at least one comparison. It does not run the view.
#' @param manager The integration owner.
#' @return One logical.
#' @noRd
integrationCoregulationAvailable <- function(manager) {
    if (!integrationCoregulationViewEnabled() || is.null(manager)) return(FALSE)
    layers <- tryCatch(integrationCoregulationLayers(manager), error = function(error) NULL)
    if (is.null(layers)) return(FALSE)
    current <- vapply(layers, function(layer) !is.null(layer$da) && identical(layer$block$status, "current"), logical(1))
    all(current) && nrow(integrationCoregulationComparisons(layers)) > 0L
}

#' The Results tab's concordance paragraphs: the sentence that points to the view where it is available, else the protein-
#' against-RNA sentences as before.
#' @param concordance `results$concordance`.
#' @param manager The integration owner.
#' @param texts The strings.
#' @return A character vector.
#' @noRd
integrationCoregulationConcordanceLines <- function(concordance, manager, texts = integrationGuiTexts()) {
    if (integrationCoregulationAvailable(manager)) return(texts[["cor_view_results_pointer"]])
    integrationConcordanceText(concordance, texts)
}

# ---------------------------------------------------------------------------------------------------------------
# The module.
# ---------------------------------------------------------------------------------------------------------------

#' The co- and anti-regulation tab's UI.
#' @param id Module id.
#' @noRd
mod_integration_coregulation_ui <- function(id) {
    ns <- shiny::NS(id)
    texts <- integrationGuiTexts()
    # KIT-438 restyle (owner, 2026-12-17): the layout idiom of the differential analysis tab (mod_omic_da_panels.R): the controls in
    # a wellPanel in rows of full-width inputs, the figure on a white rounded panel, the summary and the details in wellPanels.
    # Strings unchanged (DRAFT).
    shiny::fluidRow(shiny::column(12,
        shiny::h3(texts[["cor_view_name"]]),
        shiny::p(texts[["cor_view_intro_glyph"]]), shiny::p(texts[["cor_view_intro_grid"]]), shiny::p(texts[["cor_view_intro_source"]]),
        testid(shiny::uiOutput(ns("status")), "integration-coregulation-status"),
        shiny::div(id = ns("controls"), shiny::wellPanel(
            shiny::fluidRow(
                shiny::column(4, shiny::selectInput(ns("comparison"), texts[["cor_view_comparison_label"]], choices = character(),
                    width = "100%")),
                shiny::column(4, shiny::numericInput(ns("alpha"), texts[["cor_view_alpha_label"]], value = NA, min = 0, max = 1, step = 0.01,
                    width = "100%"), shiny::helpText(texts[["cor_view_auto_hint"]])),
                shiny::column(4, shiny::numericInput(ns("colour_limit"), texts[["cor_view_limit_label"]], value = NA, min = 0.1, step = 0.5,
                    width = "100%"), shiny::helpText(texts[["cor_view_auto_hint"]]))),
            shiny::fluidRow(
                shiny::column(4, shiny::selectInput(ns("factor"), texts[["cor_view_factor_label"]],
                    choices = stats::setNames("", texts[["cor_view_factor_none"]]), width = "100%")),
                shiny::column(4, shiny::numericInput(ns("top_n"), texts[["cor_view_topn_label"]], value = INTEGRATION_COREGULATION_TOP_N,
                    min = 1, step = 1, width = "100%")),
                shiny::column(4, testid(shiny::uiOutput(ns("filter_note")), "integration-coregulation-filter-note"))),
            if (integrationCoregulationApplyMode()) shiny::tagList(
                testid(shiny::actionButton(ns("apply"), texts[["cor_view_apply"]], class = "btn-primary"), "integration-coregulation-apply"),
                shiny::helpText(texts[["cor_view_apply_hint"]])),
            shiny::checkboxInput(ns("show_centre"), texts[["cor_view_centre_label"]], value = FALSE))),
        testid(shiny::uiOutput(ns("summary")), "integration-coregulation-summary"),
        testid(shiny::div(style = INTEGRATION_COREGULATION_PANEL_STYLE, role = "group",
            `aria-label` = "Figure: genes by the change of their RNA and of their protein. The values are in the table below the figure.",
            plotly::plotlyOutput(ns("grid"), height = "auto")),
            "integration-coregulation-grid"),
        testid(shiny::uiOutput(ns("details")), "integration-coregulation-details"),
        shiny::h4(texts[["cor_view_table_heading"]]),
        shiny::fluidRow(
            shiny::column(6, shiny::textInput(ns("search"), texts[["cor_view_search_label"]], width = "100%"),
                testid(shiny::uiOutput(ns("search_note")), "integration-coregulation-search-note")),
            shiny::column(6, shiny::selectizeInput(ns("row_choice"), texts[["cor_view_pick_label"]], choices = character(),
                options = list(maxOptions = 200L), width = "100%"),
                testid(shiny::uiOutput(ns("pick_note")), "integration-coregulation-pick-note"))),
        testid(shiny::div(DT::DTOutput(ns("table"))), "integration-coregulation-table")))
}

#' The co- and anti-regulation tab's server (KIT-438).
#' @param id Module id.
#' @param workflow_data The integration bus (`state_manager`, `integration_import`, `integration_model`, `tab_status`,
#'   `integration_coregulation`).
#' @param paths `project_dirs$integration` (unused; the view reads the import).
#' @param texts `integrationGuiTexts()`.
#' @param click The click source: a function of the plotly source id returning the click event's data (tests pass a stand-in).
#' @param probe Runs the one line of JavaScript that tells whether the browser has a WebGL context (tests pass a no-op).
#' @param mark Outlines glyphs on the drawn figure from the server (`plotlyProxy`; tests pass a recorder).
#' @param select_row Selects a row of the table from the server (tests pass a recorder).
#' @param toggle Enables or disables a control (tests pass a recorder).
#' @param read_model Reads the trained model's weights through `integrationCoregulationModel()` (tests pass a stand-in).
#' @param apply_mode Whether the settings take effect on Apply.
#' @param renderPlotlyFn The plotly renderer.
#' @param withProgressFn The progress display (`shiny::withProgress`).
#' @param search_delay Milliseconds the search waits after typing.
#' @return A list of reactives for tests: `result`, `layout`, `table`, `comparisons`, `shown`, `selected`, `selected_row`, `matched`, `marks`.
#' @noRd
mod_integration_coregulation_server <- function(id, workflow_data, paths, texts = integrationGuiTexts(),
    click = function(source) plotly::event_data("plotly_click", source = source, priority = "event"),
    probe = function(code) shinyjs::runjs(code),
    mark = function(session, shapes) plotly::plotlyProxyInvoke(plotly::plotlyProxy("grid", session), "relayout", list(shapes = shapes)),
    select_row = function(session, index) DT::selectRows(DT::dataTableProxy("table", session), index),
    toggle = function(id, enabled) shinyjs::toggleState(id, condition = enabled),
    read_model = function(manager, trained) withWorkflowStateScope(manager, function() {
        product <- hydrateSavedWorkflowEntity(manager$.context$store, trained$reference)$value
        integrationCoregulationModel(manager, product, current = TRUE)
    }),
    apply_mode = integrationCoregulationApplyMode(), renderPlotlyFn = plotly::renderPlotly, withProgressFn = shiny::withProgress,
    search_delay = 300) {
    shiny::moduleServer(id, function(input, output, session) {
        guarded <- function(expr) tryCatch(expr, error = function(error) error)
        usable <- function(x) !is.null(x) && !inherits(x, "error")
        empty_to_null <- function(x) if (is.null(x) || length(x) != 1L || is.na(x)) NULL else x
        # Heavy work only for the tab shown (the shell's `active_tab`; outside the shell, always).
        tab_shown <- shiny::reactive({
            tab <- workflow_data$active_tab
            if (is.function(tab)) identical(tab(), "coregulation") else TRUE
        })
        # Whether the tab has been shown since the last import: the heavy work starts at the first showing and is then kept (a
        # new import clears it), so going to another tab and back does not read or pair again.
        seen <- shiny::reactiveVal(FALSE)
        shiny::observeEvent(workflow_data$integration_import, seen(FALSE), ignoreNULL = FALSE, priority = 10)
        shiny::observe({
            workflow_data$integration_import
            if (tab_shown()) seen(TRUE)
        })
        # A committed import opens the tab (it needs the import only); a new import sets it back to pending.
        shiny::observeEvent(workflow_data$integration_import, {
            status <- shiny::isolate(workflow_data$tab_status)
            status$integration_coregulation <- "pending"
            workflow_data$tab_status <- status
        }, ignoreNULL = TRUE)
        # Whether the browser has a WebGL context (until the answer arrives the SVG path is used).
        session$onFlushed(function() shiny::withReactiveDomain(session, probe(sprintf(paste0("(function(){var ok=false;try{var c=document.createElement('canvas');",
            "ok=!!(c.getContext('webgl')||c.getContext('experimental-webgl'));}catch(e){}Shiny.setInputValue('%s',ok);})();"),
            session$ns("webgl")))), once = TRUE)
        webgl <- shiny::reactive(isTRUE(input$webgl))

        layers <- shiny::reactive({
            import <- workflow_data$integration_import
            manager <- workflow_data$state_manager
            if (is.null(import) || is.null(manager) || !seen()) return(NULL)
            guarded(integrationCoregulationLayers(manager))
        })
        # The pairing is built once per committed import and passed unchanged to every call (never kept, never edited).
        pairing <- shiny::reactive({
            current <- layers()
            if (!usable(current)) return(current)
            guarded(withProgressFn(message = texts[["cor_view_building"]], value = 0.5, integrationCoregulationPairingOf(current)))
        })
        comparisons <- shiny::reactive({
            current <- layers()
            if (!usable(current)) return(NULL)
            integrationCoregulationComparisons(current)
        })
        # The factor filter's model: stage B's adapter over the model the Model tab trained on this import (the Model tab clears
        # the slot on every new import, so a model on the bus is the current one).
        model <- shiny::reactive({
            trained <- workflow_data$integration_model
            manager <- workflow_data$state_manager
            if (is.null(trained) || is.null(manager) || !seen()) return(NULL)
            tryCatch(read_model(manager, trained), error = function(error) NULL)
        })
        settings_now <- shiny::reactive({
            known <- comparisons()
            comparison <- if (!is.null(known) && isTRUE(input$comparison %in% known$rna_id)) input$comparison else NULL
            factor <- if (is.null(input$factor) || !nzchar(input$factor)) NULL else input$factor
            top_n <- input$top_n
            if (!is.null(factor) && !(is.numeric(top_n) && length(top_n) == 1L && is.finite(top_n) && top_n >= 1 && top_n == round(top_n))) {
                return(guarded(integrationGuiRefuse(texts[["cor_view_topn_invalid"]], "integration_coregulation_top_n")))
            }
            list(comparison = comparison, alpha = empty_to_null(input$alpha), colour_limit = empty_to_null(input$colour_limit),
                factor = factor, top_n = if (is.null(factor)) INTEGRATION_COREGULATION_TOP_N else as.integer(top_n))
        })
        settings <- if (apply_mode) {
            shiny::eventReactive(list(input$apply, workflow_data$integration_import), settings_now(), ignoreNULL = FALSE)
        } else {
            settings_now
        }
        result <- shiny::reactive({
            current <- layers()
            if (is.null(current) || inherits(current, "error")) return(current)
            paired <- pairing()
            if (inherits(paired, "error")) return(paired)
            chosen <- settings()
            if (inherits(chosen, "error")) return(chosen)
            guarded(withProgressFn(message = texts[["cor_view_working"]], value = 0.5, integrationCoregulation(current,
                comparison = chosen$comparison, alpha = chosen$alpha, colour_limit = chosen$colour_limit, model = model(),
                factor = chosen$factor, top_n = chosen$top_n, pairing = paired)))
        })
        # Controls: the comparisons offered, the factors the model holds in both data sets, the factor filter's state.
        # A box is sent again only when what it offers changed: the value the server holds is one a pick on its way
        # would be overwritten by.
        offered <- new.env(parent = emptyenv())
        offer <- function(id, choices, selected) {
            if (identical(offered[[id]], choices)) return(invisible(NULL))
            offered[[id]] <- choices
            shiny::updateSelectInput(session, id, choices = choices, selected = selected)
        }
        shiny::observe({
            known <- comparisons()
            if (is.null(known) || !nrow(known)) return()
            offer("comparison", stats::setNames(known$rna_id, known$name),
                if (isTRUE(shiny::isolate(input$comparison) %in% known$rna_id)) shiny::isolate(input$comparison) else known$rna_id[[1L]])
        })
        shiny::observe({
            weights <- model()$weights
            current <- layers()
            factors <- character()
            if (!is.null(weights) && usable(current)) {
                held <- lapply(c(current$rna$view, current$protein$view), function(view) setdiff(names(weights[[view]]), "feature_id"))
                if (all(vapply(held, length, integer(1)) > 0L)) factors <- Reduce(intersect, held)
            }
            offer("factor", c(stats::setNames("", texts[["cor_view_factor_none"]]), stats::setNames(factors, factors)),
                shiny::isolate(input$factor) %||% "")
        })
        filter_available <- shiny::reactive({
            current <- result()
            usable(current) && isTRUE(current$settings$filter$available)
        })
        shiny::observe({
            # Read so that the state is sent again once the controls are drawn: a message sent before that is lost.
            input$factor
            input$top_n
            # The module's own N refusal keeps the controls as they were, so the number can be corrected.
            if (inherits(result(), "integration_coregulation_top_n")) return()
            toggle("factor", filter_available())
            toggle("top_n", filter_available())
        })
        # The page: the controls show once there are two omics to compare; before, the box above them says what is missing.
        shiny::observe({
            shinyjs::toggle("controls", condition = isTRUE(nrow(comparisons()) > 0L))
        })
        shiny::observe({
            ready <- usable(result())
            setOmicPageState(workflow_data, "integration_coregulation", list(state = if (ready) "done" else "not_ready",
                button = texts[["cor_view_apply"]], omic_name = "the omic named below"))
        })
        output$filter_note <- shiny::renderUI({
            # Audit M3: the factor filter reads the trained model; a model of an earlier table is said to be one.
            stale <- if (!is.null(workflow_data$integration_model)) integrationStaleModelUi(workflow_data, texts)
            current <- result()
            if (!usable(current) || isTRUE(current$settings$filter$available)) return(stale)
            shiny::tagList(stale, shiny::p(sprintf(texts[["cor_view_factor_unavailable"]], current$settings$filter$reason)))
        })

        view_layout <- shiny::reactive({
            current <- result()
            if (!usable(current)) return(NULL)
            integrationCoregulationLayoutOf(current, webgl(), isTRUE(input$show_centre))
        })
        # A table that cannot be built is shown as a sentence under the search box and logged; an error here must never reach an
        # observer (it closes the session).
        table_built <- shiny::reactive({
            current <- result()
            if (!usable(current)) return(NULL)
            built <- guarded(integrationCoregulationTable(current, layers(), texts))
            if (inherits(built, "error")) logger::log_warn(sprintf("Co-/anti-regulation table not built: %s", conditionMessage(built)))
            built
        })
        table_data <- shiny::reactive({
            built <- table_built()
            if (usable(built)) built else NULL
        })
        query <- shiny::debounce(shiny::reactive(input$search %||% ""), search_delay)
        hits <- shiny::reactive({
            table <- table_data()
            if (is.null(table)) return(NULL)
            integrationCoregulationSearch(table, query())
        })
        shown_ids <- shiny::reactive({
            table <- table_data()
            if (is.null(table)) return(character())
            found <- hits()
            if (is.null(found)) table$id else table$id[found]
        })
        matched <- shiny::reactive({
            found <- hits()
            if (is.null(found)) return(character())
            ids <- table_data()$id[found]
            ids[!startsWith(ids, "feature:")]
        })

        # The selected row: set by a click on a glyph, a row of the table or the keyboard route's choice.
        selected <- shiny::reactiveVal(NULL)
        selected_row <- shiny::reactive({
            id <- selected()
            if (is.null(id)) return(NULL)
            at <- match(id, shown_ids())
            if (is.na(at)) NULL else at
        })
        shiny::observeEvent(result(), selected(NULL), ignoreInit = TRUE)
        clicked <- shiny::reactive(click(session$ns("grid")))
        shiny::observeEvent(clicked(), {
            event <- clicked()
            id <- if (is.null(event) || is.null(event$customdata)) NULL else as.character(unlist(event$customdata))[[1L]]
            current <- result()
            if (!is.null(id) && usable(current) && id %in% current$pairs$pair_id) selected(id)
        })
        shiny::observeEvent(input$table_rows_selected, {
            id <- shown_ids()[input$table_rows_selected]
            if (length(id) == 1L && !is.na(id)) selected(id)
        })
        shiny::observeEvent(input$row_choice, {
            if (nzchar(input$row_choice %||% "") && !identical(input$row_choice, selected())) selected(input$row_choice)
        })
        shiny::observe({
            row <- selected_row()
            if (!is.null(row)) select_row(session, row)
        })
        marks <- shiny::reactive(integrationCoregulationMarkShapes(view_layout(), selected(), matched()))
        shiny::observeEvent(marks(), mark(session, marks()$shapes), ignoreInit = TRUE)

        output$status <- shiny::renderUI({
            current <- result()
            if (is.null(current)) return(shiny::div(class = "alert alert-info", texts[["cor_view_not_imported"]]))
            if (inherits(current, "error")) {
                refusal <- integrationRefusalText(current, texts)
                missing <- inherits(current, "integration_coregulation_views") || inherits(current, "integration_coregulation_no_da")
                return(integrationRefusalUi(refusal$sentence, refusal$detail,
                    class = if (missing) "alert alert-warning" else "alert alert-danger", texts = texts))
            }
            layout <- view_layout()
            shiny::tagList(
                if (!webgl() && !is.null(layout) && sum(layout$cells$total[!layout$cells$collapsed]) > INTEGRATION_COREGULATION_SVG_LIMIT) {
                    shiny::div(class = "alert alert-info", texts[["cor_view_no_webgl"]])
                })
        })
        output$summary <- shiny::renderUI({
            current <- result()
            shiny::req(usable(current))
            shiny::wellPanel(integrationCoregulationSummaryUi(current, texts))
        })
        output$grid <- renderPlotlyFn({
            layout <- view_layout()
            shiny::req(!is.null(layout))
            integrationCoregulationFigure(layout, result(), texts, source = session$ns("grid"),
                marks = shiny::isolate(marks()$shapes))
        })
        output$details <- shiny::renderUI({
            current <- result()
            id <- selected()
            body <- if (usable(current) && !is.null(id)) integrationCoregulationDetails(current, id, texts)
            shiny::wellPanel(role = "status", `aria-live` = "polite", shiny::h4(texts[["cor_view_details_heading"]]),
                if (is.null(body)) shiny::p(texts[["cor_view_details_none"]]) else shiny::tags$table(class = "table table-condensed",
                    shiny::tags$tbody(lapply(seq_len(nrow(body)), function(i)
                        shiny::tags$tr(shiny::tags$th(body$field[[i]]), shiny::tags$td(body$value[[i]]))))))
        })
        output$search_note <- shiny::renderUI({
            failed <- table_built()
            if (inherits(failed, "error")) {
                refusal <- integrationRefusalText(failed, texts)
                return(integrationRefusalUi(refusal$sentence, refusal$detail, texts = texts))
            }
            table <- table_data()
            found <- hits()
            if (is.null(table) || is.null(found)) return(NULL)
            if (!length(found)) return(shiny::p(texts[["cor_view_search_none"]]))
            outlined <- marks()
            shiny::tagList(shiny::p(sprintf(texts[["cor_view_search_found"]], length(found), length(table$id))),
                if (outlined$n_outlined >= INTEGRATION_COREGULATION_MARK_LIMIT && outlined$n_matched > outlined$n_outlined) {
                    shiny::p(sprintf(texts[["cor_view_marks_limited"]], outlined$n_outlined, outlined$n_matched))
                })
        })
        output$pick_note <- shiny::renderUI({
            if (length(shown_ids()) > INTEGRATION_COREGULATION_PICK_LIMIT) {
                shiny::p(sprintf(texts[["cor_view_pick_limited"]], INTEGRATION_COREGULATION_PICK_LIMIT))
            }
        })
        # The keyboard route: a labelled choice over the table's rows (the first rows when the table is long).
        shiny::observe({
            table <- table_data()
            if (is.null(table)) return()
            ids <- shown_ids()
            keep <- utils::head(match(ids, table$id), INTEGRATION_COREGULATION_PICK_LIMIT)
            labels <- paste(table$display[[1L]][keep], table$display[[2L]][keep], sep = ": ")
            shiny::updateSelectizeInput(session, "row_choice", choices = c(stats::setNames("", ""), stats::setNames(table$id[keep], labels)),
                selected = shiny::isolate(selected()) %||% "", server = FALSE)
        })
        output$table <- DT::renderDT({
            table <- table_data()
            shiny::req(!is.null(table))
            found <- hits()
            display <- if (is.null(found)) table$display else table$display[found, , drop = FALSE]
            DT::datatable(display, rownames = FALSE, selection = list(mode = "single", selected = shiny::isolate(selected_row())),
                options = list(pageLength = 25, scrollX = TRUE, searching = FALSE))
        })
        shiny::observe({
            current <- result()
            if (!usable(current)) return()
            workflow_data$integration_coregulation <- list(comparison = current$settings$comparison$rna_id,
                alpha = current$settings$alpha, colour_limit = current$settings$colour_limit)
            # UX review G3-33: the step is done once its grid can be drawn.
            status <- shiny::isolate(workflow_data$tab_status)
            if (!identical(status$integration_coregulation, "complete")) {
                status$integration_coregulation <- "complete"
                workflow_data$tab_status <- status
            }
        })
        list(result = result, layout = view_layout, table = table_data, comparisons = comparisons, shown = shown_ids,
            selected = selected, selected_row = selected_row, matched = matched, marks = marks)
    })
}
