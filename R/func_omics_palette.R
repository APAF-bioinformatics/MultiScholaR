# One colour-blind-safe set of colours for every omic, on screen and in saved figures (owner-approved 29 Dec 2026).
# Only the look: nothing here changes what is drawn.

# Okabe and Ito's colours, the two most used first.
OMICS_GROUP_COLOURS <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")

#' Colours for groups. Up to eight stay apart for the three kinds of colour blindness; beyond that they are lighter
#' and darker shades of the eight, which colour alone cannot keep apart.
#' A group has the same colour in every figure of an analysis: give all of the design's groups, not only those a figure
#' shows, and pick the figure's groups by name. Colours are given out alphabetically (the same on every computer) over
#' all of a factor's levels (as `omicsFigureDesign()` makes them), so that sorting or removing samples changes no colour.
#' The vector itself lists the groups as a legend does (factor levels, else sorted), which ggplot2 follows.
#' @param design_groups The design's group column (or its group levels).
#' @return A colour vector named by group, in legend order (empty for no groups).
#' @noRd
omicsGroupColours <- function(design_groups) {
    groups <- if (is.factor(design_groups)) levels(design_groups) else sort(unique(as.character(design_groups)))
    groups <- groups[!is.na(groups) & nzchar(groups)]
    n <- length(groups)
    base <- length(OMICS_GROUP_COLOURS)
    colours <- if (n <= base) OMICS_GROUP_COLOURS[seq_len(n)] else {
        # Black darkened is black again, so it is left out of the darker shades.
        shades <- c(OMICS_GROUP_COLOURS, mixOmicsColours("#FFFFFF", 0.5), mixOmicsColours("#000000", 0.4)[-base])
        if (n <= length(shades)) shades[seq_len(n)] else grDevices::colorRampPalette(shades)(n)
    }
    stats::setNames(colours, sort(groups, method = "radix"))[groups]
}

#' The eight colours mixed with another one (`share` of it).
#' @noRd
mixOmicsColours <- function(with, share) {
    mixed <- (1 - share) * grDevices::col2rgb(OMICS_GROUP_COLOURS) + share * as.vector(grDevices::col2rgb(with))
    grDevices::rgb(mixed[1L, ], mixed[2L, ], mixed[3L, ], maxColorValue = 255)
}

#' The colours of higher, lower and not significant, for volcano plots and up/down marks.
#' @noRd
omicsDirectionColours <- function() c(Up = "#D55E00", Down = "#0072B2", NS = "grey70")

#' The colour scale of a heat map of row z-scores: blue below the mean, white at it, red above.
#' @param limit The value at which the colour is fullest.
#' @return A `circlize::colorRamp2` function.
#' @noRd
omicsHeatmapColours <- function(limit = 2) {
    circlize::colorRamp2(c(-limit, 0, limit), c("#2166AC", "#F7F7F7", "#B2182B"))
}

#' The interactive volcano's colours for down, not significant and up, in Glimma's order.
#' @noRd
omicsGlimmaStatusColours <- function() c(omicsDirectionColours()[["Down"]], "silver", omicsDirectionColours()[["Up"]])

#' A figure whose data name its colours `red` (higher) and `blue` (lower) draws them as the shared ones; the data stay.
#' @noRd
omicsSafeColourNames <- function(colours) {
    colours[colours %in% "red"] <- omicsDirectionColours()[["Up"]]
    colours[colours %in% "blue"] <- omicsDirectionColours()[["Down"]]
    colours
}

#' The four marks of the fold-change volcano, whose data name them by colour: not significant (black), a large fold
#' change that is not significant (orange), and significant with a small (blue) or large (purple) fold change.
#' @noRd
omicsSignificanceColours <- function(names) {
    shared <- c(black = "grey40", orange = "#E69F00", blue = "#56B4E9", purple = "#CC79A7")
    ifelse(names %in% names(shared), unname(shared[names]), names)
}

#' The values of each text column of a design: factor levels, else sorted.
#' @noRd
omicsDesignFigureLevels <- function(design, sample_id = character()) {
    columns <- setdiff(names(design), sample_id)
    columns <- columns[vapply(design[columns], function(x) is.factor(x) || is.character(x), logical(1))]
    lapply(stats::setNames(nm = columns), function(column) {
        x <- design[[column]]
        if (is.factor(x)) levels(x) else sort(unique(x[!is.na(x)]))
    })
}

#' Record, on an object built at the design step, every group (and every value of the other text columns) of the design,
#' so that a group keeps its colour in every later figure, also after all samples of another group are removed.
#' @noRd
omicsStampFigureLevels <- function(object) {
    args <- if (is.list(object@args)) object@args else list()
    args$figure_levels <- omicsDesignFigureLevels(object@design_matrix, object@sample_id)
    object@args <- args
    object
}

#' A design as the figures take it: a recorded column that has lost a value becomes a factor over the design's full list,
#' so the values left keep their colours. A column that still holds every value, or holds one the record does not (the
#' design was changed by hand), stays as it is.
#' @noRd
omicsApplyFigureLevels <- function(design, levels) {
    for (column in intersect(names(levels), names(design))) {
        values <- as.character(design[[column]])
        known <- as.character(unlist(levels[[column]]))
        present <- unique(values[!is.na(values)])
        if (all(present %in% known) && length(present) < length(known)) design[[column]] <- factor(values, levels = known)
    }
    design
}

#' @rdname omicsApplyFigureLevels
#' @noRd
omicsFigureDesign <- function(object) {
    args <- if (methods::.hasSlot(object, "args")) object@args
    omicsApplyFigureLevels(object@design_matrix, if (is.list(args)) args$figure_levels)
}

#' The groups as a figure lists them: only those its samples are in.
#' @noRd
omicsShownGroups <- function(groups) if (is.factor(groups)) droplevels(groups) else groups

#' An object's arguments without the figures' record of the design's values, which is no analysis setting: for every list
#' or print of the settings.
#' @noRd
omicsAnalysisArgs <- function(args) {
    if (is.list(args)) args$figure_levels <- NULL
    args
}

#' A differential heat map as the app shows it: the colour scale's legend and the group (and cluster) legends stacked in
#' one column, so their titles cannot run into each other, with room at the right edge: the app's device draws text a
#' little wider than it measures it, which cut the last letter off long names. The title is drawn over the whole width
#' of the picture and wrapped to it, so that long comparison names are readable. `plot` itself is not changed. Anything
#' else is returned as it is.
#' @param args Further arguments of `ComplexHeatmap::draw()`: the app's legends and padding, or none for a saved file.
#' @param keep_if_fits For a saved file: draw the title as ComplexHeatmap does where it is not cut off there.
#' @noRd
omicsDrawHeatmap <- function(plot, args = list(merge_legend = TRUE, padding = grid::unit(c(2, 2, 2, 8), "mm")),
        keep_if_fits = FALSE) {
    if (!methods::is(plot, "Heatmap")) return(plot)
    title <- as.character(plot@column_title)
    if (!length(title) || !nzchar(title[[1L]]) || (keep_if_fits && omicsHeatmapTitleFits(plot, args))) {
        return(invisible(do.call(ComplexHeatmap::draw, c(list(plot), args))))
    }
    gp <- plot@column_title_param$gp %||% grid::gpar(fontsize = 13.2)
    grid::grid.newpage()
    # 0.92: the same margin for the app's device drawing text wider than it measures it
    lines <- omicsHeatmapTitleLines(title[[1L]], gp, grDevices::dev.size("in")[[1L]])
    heading <- grid::textGrob(paste(lines, collapse = "\n"), gp = gp)
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(2L, 1L, heights = grid::unit.c(
        grid::grobHeight(heading) + grid::unit(4, "mm"), grid::unit(1, "null")))))
    on.exit(grid::popViewport(), add = TRUE)
    grid::pushViewport(grid::viewport(layout.pos.row = 1L))
    grid::grid.draw(heading)
    grid::popViewport()
    grid::pushViewport(grid::viewport(layout.pos.row = 2L))
    on.exit(grid::popViewport(), add = TRUE, after = FALSE)
    plot@column_title <- character(0)
    invisible(do.call(ComplexHeatmap::draw, c(list(plot, newpage = FALSE), args)))
}

#' The lines of a heat map title drawn over a picture `inches` wide, measured on the current device.
#' @noRd
omicsHeatmapTitleLines <- function(title, gp, inches) {
    # 0.92: the same margin for the app's device drawing text wider than it measures it
    omicsWrapText(title, 0.92 * inches, function(text)
        grid::convertWidth(grid::grobWidth(grid::textGrob(text, gp = gp)), "in", valueOnly = TRUE))
}

#' Whether a heat map title is broken into other lines at another width of the screen's picture, in pixels at 72 to the
#' inch. Both widths are measured on one scratch device, so that nothing of the heat map is drawn.
#' @noRd
omicsHeatmapTitleRewraps <- function(title, gp, from, to) {
    omicsOnScratchDevice(to / 72, 1, device = omicsTextDevice(),
        code = !identical(omicsHeatmapTitleLines(title, gp, from / 72), omicsHeatmapTitleLines(title, gp, to / 72)))
}

#' The device a png is written with (ggsave and renderPlot take ragg's when it is installed).
#' @noRd
omicsTextDevice <- function() {
    if (rlang::is_installed("ragg")) getExportedValue("ragg", "agg_png") else grDevices::png
}

#' Whether the title of a heat map, centred over it, lies within the picture: found on a scratch device of the same
#' size, so that nothing is drawn on the device of the picture.
#' @noRd
omicsHeatmapTitleFits <- function(plot, args) {
    title <- as.character(plot@column_title)
    size <- grDevices::dev.size("in")
    omicsOnScratchDevice(size[[1L]], size[[2L]], {
        do.call(ComplexHeatmap::draw, c(list(plot), args))
        # ComplexHeatmap evaluates the code in a frame of its own, so what is read there is kept in an environment
        found <- new.env(parent = emptyenv())
        ComplexHeatmap::decorate_column_title(plot@name, {
            found$at <- grid::convertX(grid::deviceLoc(grid::unit(0.5, "npc"), grid::unit(0.5, "npc"))$x, "in",
                valueOnly = TRUE)
            found$width <- grid::convertWidth(grid::grobWidth(grid::textGrob(title[[1L]],
                gp = plot@column_title_param$gp %||% grid::gpar(fontsize = 13.2))), "in", valueOnly = TRUE)
        })
        # 1.02: a device may draw text a little wider than it measures it
        isTRUE(1.02 * found$width / 2 <= min(found$at, size[[1L]] - found$at))
    })
}

#' A ggplot figure whose title or subtitle would be cut off in a file of this size gets it on further lines, at its own
#' alignment; a figure whose titles fit, and anything that is not a ggplot, is returned as it is.
#' @param width,height The file, in inches.
#' @param dpi The file's own: ggplot2 keeps what it measured, so a measurement at another dpi moves labels in the file.
#' @noRd
omicsFitFigureTitle <- function(figure, width, height, dpi = 300) {
    if (!inherits(figure, "ggplot")) return(figure)
    elements <- c(title = "plot.title", subtitle = "plot.subtitle")
    texts <- Filter(function(text) is.character(text) && length(text) == 1L && nzchar(text),
        stats::setNames(lapply(names(elements), function(name) figure$labels[[name]]), names(elements)))
    if (!length(texts)) return(figure)
    # measured on the device ggsave writes a png with, as the text will be drawn
    wrapped <- omicsOnScratchDevice(width, height, device = omicsTextDevice(), res = dpi, code = {
        table <- ggplot2::ggplotGrob(figure)
        inches <- function(at) if (length(at)) sum(grid::convertWidth(table$widths[at], "in", valueOnly = TRUE)) else 0
        theme <- ggplot2::theme_get() + figure$theme
        lapply(stats::setNames(nm = names(texts)), function(name) {
            cell <- table$layout[table$layout$name == name, ]
            left <- inches(seq_len(cell$l - 1L))
            right <- inches(seq_along(table$widths)[-seq_len(cell$r)])
            style <- ggplot2::calc_element(elements[[name]], theme)
            hjust <- style$hjust %||% 0
            # the room a line has about the point it is aligned on
            at <- left + hjust * (width - left - right)
            room <- min(if (hjust > 0) at / hjust else Inf, if (hjust < 1) (width - at) / (1 - hjust) else Inf)
            gp <- grid::gpar(fontsize = style$size, fontfamily = style$family, fontface = style$face)
            paste(omicsWrapText(texts[[name]], room, function(text)
                grid::convertWidth(grid::grobWidth(grid::textGrob(text, gp = gp)), "in", valueOnly = TRUE)),
                collapse = "\n")
        })
    })
    changed <- wrapped[!vapply(names(wrapped), function(name) identical(wrapped[[name]], texts[[name]]), logical(1))]
    if (!length(changed)) return(figure)
    figure + do.call(ggplot2::labs, changed)
}

#' `code` run on a bitmap device of this size that is thrown away, the current device kept.
#' @noRd
omicsOnScratchDevice <- function(width, height, code, device = grDevices::png, res = 300) {
    current <- grDevices::dev.cur()
    file <- tempfile(fileext = ".png")
    device(file, width = width, height = height, units = "in", res = res)
    on.exit({
        grDevices::dev.off()
        if (current > 1L) grDevices::dev.set(current)
        unlink(file)
    })
    code
}

#' Text broken into lines no wider than `room`: at spaces and after underscores, inside a part only when the part alone
#' is too wide. No character but a space at a break is left out; the text's own line breaks stay.
#' @param width A function giving the width of a text in the unit of `room`.
#' @noRd
omicsWrapText <- function(text, room, width) {
    wrap <- function(line) {
        parts <- regmatches(line, gregexpr("[^ _]*[ _]|[^ _]+", line))[[1L]]
        parts <- unlist(lapply(parts, function(part) if (width(trimws(part)) <= room) part else
            strsplit(part, "")[[1L]]))
        lines <- character()
        current <- ""
        for (part in parts) {
            if (nzchar(current) && width(trimws(paste0(current, part), "right")) > room) {
                lines <- c(lines, current)
                current <- part
            } else current <- paste0(current, part)
        }
        trimws(c(lines, current), "right")
    }
    unlist(lapply(strsplit(text, "\n", fixed = TRUE)[[1L]], wrap))
}

#' Each sample's colour by its group, in the samples' order, or NULL without groups.
#' @noRd
omicsSampleColours <- function(groups) {
    if (!length(groups)) return(NULL)
    unname(omicsGroupColours(groups)[as.character(groups)])
}

#' The colour and fill scales of a figure by group.
#' @noRd
omicsGroupScales <- function(groups, aesthetics = c("colour", "fill")) {
    ggplot2::scale_color_manual(values = omicsGroupColours(groups), aesthetics = aesthetics)
}
