# One colour-blind-safe set of colours for every omic, on screen and in saved figures (owner-approved 29 Dec 2026).
# Only the look: nothing here changes what is drawn.

# Okabe and Ito's colours, the two most used first.
OMICS_GROUP_COLOURS <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")

#' Colours for groups. Up to eight stay apart for the three kinds of colour blindness; beyond that they are lighter
#' and darker shades of the eight, which colour alone cannot keep apart.
#' A group has the same colour in every figure of an analysis: give all of the design's groups, not only those a figure
#' shows, and pick the figure's groups by name. The order is the factor levels where the groups are a factor, else
#' alphabetical, so that sorting or removing samples changes no colour.
#' @param design_groups The design's group column (or its group levels).
#' @return A colour vector named by group (empty for no groups).
#' @noRd
omicsGroupColours <- function(design_groups) {
    groups <- if (is.factor(design_groups)) levels(design_groups) else
        sort(unique(as.character(design_groups)), method = "radix")
    groups <- groups[!is.na(groups) & nzchar(groups)]
    n <- length(groups)
    base <- length(OMICS_GROUP_COLOURS)
    colours <- if (n <= base) OMICS_GROUP_COLOURS[seq_len(n)] else {
        # Black darkened is black again, so it is left out of the darker shades.
        shades <- c(OMICS_GROUP_COLOURS, mixOmicsColours("#FFFFFF", 0.5), mixOmicsColours("#000000", 0.4)[-base])
        if (n <= length(shades)) shades[seq_len(n)] else grDevices::colorRampPalette(shades)(n)
    }
    stats::setNames(colours, groups)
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
