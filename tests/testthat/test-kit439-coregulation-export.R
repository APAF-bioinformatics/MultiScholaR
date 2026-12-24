# KIT-439: the static, publication-quality export of the co-/anti-regulation view (stage D of KIT-436): the figure
# (`integrationCoregulationPlot()`), its capacity and size rules, its writer and the save through the publication path
# (`integrationCoregulationSave()`), with the three tables and the legend text. Synthetic fixture: helper-kit436-coregulation.R.
# Every block opens with an `exists()` expectation on the new function it calls and returns after a failed opener.

# A deterministic label width (1.15 mm per character: a label of 8 characters is 9.2 mm, as KIT-436 D9 assumes), so that the
# hand-computed capacities below do not depend on a font.
k439Measure <- function(labels) 1.15 * nchar(labels)

k439Result <- function(...) integrationCoregulation(k436CoregulationLayers(), ...)

# The page sizes (mm) and the hand-computed inner glyph area of a cell (mm): the page minus the margins (1.5), the row strip (7),
# the x-axis band (7) and the legend block (28 single, 20 double), divided by three, less the cell's pad (0.8 each side) and its
# header (5).
k439Single <- c(width = 84, height = 120)
k439Double <- c(width = 177, height = 150)
k439InnerSingle <- c(width = 23.0666667, height = 21.5333333)
k439InnerDouble <- c(width = 54.0666667, height = 34.2)

k439Layers <- function(plot, geom) which(vapply(plot$layers, function(layer) inherits(layer$geom, geom), logical(1)))

k439Labels <- function(plot) unlist(lapply(k439Layers(plot, "GeomText"), function(i) as.character(ggplot2::layer_data(plot, i)$label)))

k439PngDim <- function(path) {
    bytes <- as.integer(readBin(path, "raw", 24L))
    c(width = sum(bytes[17:20] * 256^(3:0)), height = sum(bytes[21:24] * 256^(3:0)))
}

# The page box of a pdf in points, from its bytes (cairo 1.16 writes the page dictionary uncompressed).
k439MediaBox <- function(path) {
    hit <- grepRaw("/MediaBox *\\[[^]]*\\]", readBin(path, "raw", file.size(path)), value = TRUE)
    if (!length(hit)) return(NULL)
    numbers <- strsplit(trimws(gsub("[^0-9. ]", " ", rawToChar(hit))), " +")[[1L]]
    as.numeric(numbers[nzchar(numbers)])
}

# The width of labels at 6 pt in the named device's own font, in mm, measured by the test itself.
k439OwnWidth <- function(keys, format = "pdf") {
    file <- tempfile(fileext = paste0(".", format))
    if (!isTRUE(capabilities("cairo"))) grDevices::pdf(file)
    else if (identical(format, "png")) grDevices::png(file, width = 2, height = 2, units = "in", res = 600, type = "cairo")
    else Cairo::CairoPDF(file, width = 2, height = 2)
    on.exit({ grDevices::dev.off(); unlink(file) })
    # the Cairo package's pdf device draws 0.5 pt larger than asked: ask for 5.5 pt to draw 6 pt
    size <- if (identical(format, "pdf") && isTRUE(capabilities("cairo"))) 5.5 else 6
    vapply(keys, function(key) grid::convertWidth(grid::grobWidth(grid::textGrob(key, gp = grid::gpar(fontsize = size, fontfamily = "sans"))),
        "mm", valueOnly = TRUE), numeric(1))
}

# A manager with the fixture imported, the layers read from it, the result, and the folders of a project.
k439Project <- function(env = parent.frame()) {
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    root <- withr::local_tempdir(.local_envir = env)
    imported <- k436CoregulationImport(root, env = env)
    dir.create(file.path(root, "scripts"), recursive = TRUE)
    list(manager = imported$manager, root = root, paths = list(results_dir = file.path(root, "results"),
        source_dir = file.path(root, "scripts")), result = integrationCoregulation(integrationCoregulationLayers(imported$manager)))
}

test_that("KIT-439 P1: the plot has the nine cells, shapes 21 and 22 only, the fill limits, the three legend parts and stage B's counts", {
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    result <- k439Result(colour_limit = 1)
    texts <- integrationCoregulationTexts()
    plot <- integrationCoregulationPlot(result, "double", "gene", texts, measure = k439Measure)
    expect_s3_class(plot, "patchwork")
    layout <- attr(plot, "coregulation_layout")
    parts <- attr(plot, "coregulation_parts")
    cells <- integrationCoregulationCells()
    expect_identical(layout$cells$cell, cells$cell)
    expect_identical(unname(layout$cells$count), unname(as.integer(result$counts$cells[cells$cell])))
    expect_identical(layout$cells$n, layout$cells$count)
    shapes <- unlist(lapply(k439Layers(parts$grid, "GeomPoint"), function(i) unique(ggplot2::layer_data(parts$grid, i)$shape)))
    expect_setequal(shapes, c(21, 22))
    limit <- result$settings$colour_limit
    for (part in parts[c("grid", "legend")]) expect_equal(part$scales$get_scales("fill")$limits, c(-limit, limit))
    values <- unlist(lapply(k439Layers(parts$grid, "GeomPoint"), function(i) parts$grid$layers[[i]]$data$value))
    expect_true(length(values) > 0L && all(abs(values) <= limit + 1e-12))
    expect_gt(sum(result$counts$clamped), 0L)
    expect_true(any(abs(values) == limit))
    grid_labels <- k439Labels(parts$grid)
    flat <- gsub("\n", " ", grid_labels, fixed = TRUE)
    expect_true(all(sprintf(texts[["cor_fig_count"]], layout$cells$count) %in% flat))
    expect_true(sprintf(texts[["cor_fig_centre"]], layout$cells$count[layout$cells$cell == "rna_none_protein_none"]) %in% flat)
    expect_identical(layout$cells$drawn[layout$cells$cell == "rna_none_protein_none"], 0L)
    # the axes (owner, 2026-12-17): drawn once each, as one continuous arrow line and one label; no per-column or per-row header text,
    # and no line round any cell (the cell fills carry no outline)
    expect_false(any(c(texts[["cor_col_rna_down"]], texts[["cor_col_rna_up"]], texts[["cor_row_protein_up"]], texts[["cor_row_protein_down"]]) %in% flat))
    expect_identical(sum(flat == texts[["cor_fig_axis_rna"]]), 1L)
    expect_identical(sum(flat == texts[["cor_fig_axis_protein"]]), 1L)
    segments <- k439Layers(parts$grid, "GeomSegment")
    expect_length(segments, 2L)
    for (i in segments) {
        expect_false(is.null(parts$grid$layers[[i]]$geom_params$arrow))
        expect_identical(nrow(ggplot2::layer_data(parts$grid, i)), 1L)
    }
    left <- min(layout$cells$left)
    bottom <- min(layout$cells$top) - layout$cell_height
    top <- max(layout$cells$top)
    x_axis <- ggplot2::layer_data(parts$grid, segments[[1L]])
    y_axis <- ggplot2::layer_data(parts$grid, segments[[2L]])
    expect_true(x_axis$y == x_axis$yend && x_axis$y < bottom && abs(x_axis$x - left) < 1e-9 && abs(x_axis$xend - max(layout$cells$left + layout$cell_width)) < 1e-9)
    expect_true(y_axis$x == y_axis$xend && y_axis$x < left && abs(y_axis$y - bottom) < 1e-9 && abs(y_axis$yend - top) < 1e-9)
    for (i in k439Layers(parts$grid, "GeomRect")) expect_true(all(is.na(ggplot2::layer_data(parts$grid, i)$colour)))
    # the legend: the colour bar with its end labels, the shape key, the glyph key
    legend <- k439Labels(parts$legend)
    fmt <- function(x) format(x, digits = 6, trim = TRUE)
    expected <- c(texts[["cor_fig_bar_title"]], sprintf(texts[["cor_fig_bar_low"]], fmt(limit)), sprintf(texts[["cor_fig_bar_high"]], fmt(limit)),
        sprintf(texts[["cor_fig_key_called"]], fmt(result$settings$alpha)), sprintf(texts[["cor_fig_key_not"]], texts[["cor_band_none"]]),
        texts[["cor_fig_key_top"]], texts[["cor_fig_key_bottom"]])
    expect_true(all(expected %in% legend))
    # the drawn glyphs are tested pairs
    expect_true(all(layout$drawn_pairs %in% result$pairs$pair_id[result$pairs$tested]))
    expect_identical(length(layout$drawn_pairs), sum(layout$cells$drawn))
})

test_that("KIT-439 P1: with the factor filter on, the figure draws the subset and its counts", {
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    result <- k439Result(model = k436CoregulationModel(), factor = "Factor1", top_n = 5L)
    expect_true(result$settings$filter$active)
    layout <- attr(integrationCoregulationPlot(result, "double", "none", integrationCoregulationTexts()), "coregulation_layout")
    cells <- integrationCoregulationCells()$cell
    expect_identical(unname(layout$cells$count), unname(as.integer(result$counts$subset$cells[cells])))
    expect_true(all(layout$drawn_pairs %in% result$pairs$pair_id[result$pairs$tested & result$pairs$kept]))
    expect_lt(sum(layout$cells$count), sum(result$counts$cells))
})

test_that("KIT-439 P2: capacities are the hand-computed constants; drawn glyphs stay within them; overflow is stated", {
    expect_true(exists("integrationCoregulationCapacity", mode = "function"))
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationCapacity", mode = "function") || !exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    capacity <- integrationCoregulationCapacity
    # floor((W + 0.6) / 2.8) * floor((H + 1.0) / 5.4) without labels
    expect_identical(capacity(k439InnerSingle[["width"]], k439InnerSingle[["height"]]), 32L)
    expect_identical(capacity(k439InnerDouble[["width"]], k439InnerDouble[["height"]]), 114L)
    # with labels: pitch (label + 0.6) by (4.4 + 2.4 + 1.0 = 7.8); a label of 8 characters is 9.2 mm, of 13 characters 14.95 mm
    expect_identical(capacity(k439InnerSingle[["width"]], k439InnerSingle[["height"]], rep(9.2, 100L)), 4L)
    expect_identical(capacity(k439InnerDouble[["width"]], k439InnerDouble[["height"]], rep(9.2, 100L)), 20L)
    expect_identical(capacity(k439InnerSingle[["width"]], k439InnerSingle[["height"]], rep(14.95, 100L)), 2L)
    expect_identical(capacity(k439InnerDouble[["width"]], k439InnerDouble[["height"]], rep(14.95, 100L)), 12L)
    expect_identical(capacity(k439InnerSingle[["width"]], k439InnerSingle[["height"]], rep(6.9, 100L)), 6L)
    result <- k439Result()
    texts <- integrationCoregulationTexts()
    centre <- "rna_none_protein_none"
    for (preset in c("single", "double")) {
        inner <- if (identical(preset, "single")) k439InnerSingle else k439InnerDouble
        none <- attr(integrationCoregulationPlot(result, preset, "none", texts), "coregulation_layout")
        expect_equal(unname(none$inner), unname(inner), tolerance = 1e-6)
        outer <- none$cells$cell != centre
        expect_true(all(none$cells$capacity[outer] == if (identical(preset, "single")) 32L else 114L))
        expect_true(all(none$cells$drawn <= pmax(none$cells$capacity, 0L)))
        expect_true(all(none$cells$drawn[outer] == none$cells$n[outer]))
        expect_identical(none$cells$drawn[!outer], 0L)
        expect_false(any(grepl("more not drawn", k439Labels(attr(integrationCoregulationPlot(result, preset, "none", texts), "coregulation_parts")$grid))))
    }
    # labelled, 6-character keys (6.9 mm): the single column names 6 per cell; the cell of 8 names 6 and draws the other 2 without a name
    # (B: two labelled rows of 3, one row of unlabelled glyphs below), so that nothing is left out: no "more not drawn" line
    single <- integrationCoregulationPlot(result, "single", "gene", texts, measure = k439Measure)
    layout <- attr(single, "coregulation_layout")
    expect_true("labelled" %in% names(layout$placed))
    if (!"labelled" %in% names(layout$placed)) return(invisible())
    row <- layout$cells[layout$cells$cell == "rna_up_protein_up", ]
    expect_identical(c(row$n, row$capacity, row$drawn, row$named, row$more), c(8L, 8L, 8L, 6L, 0L))
    expect_identical(sum(layout$cells$more), 0L)
    expect_identical(sum(!layout$placed$labelled), 2L)
    expect_identical(sum(grepl("more not drawn", k439Labels(attr(single, "coregulation_parts")$grid))), 0L)
    # 13-character keys (14.95 mm): the single column names 1 or 2 per cell and draws the rest without a name up to 17 (B)
    long <- result
    long$pairs$gene_key <- sprintf("SAOUHSC_%05d", seq_len(nrow(long$pairs)))
    expect_true(all(nchar(long$pairs$gene_key) == 13L))
    layout13 <- attr(integrationCoregulationPlot(long, "single", "gene", texts, measure = k439Measure), "coregulation_layout")
    for (cell in c("rna_up_protein_up", "rna_up_protein_down", "rna_up_protein_none")) {
        row <- layout13$cells[layout13$cells$cell == cell, ]
        expect_identical(row$drawn, min(row$n, 17L), info = cell)
        expect_true(row$named %in% 1:2, info = cell)
    }
    layout13d <- attr(integrationCoregulationPlot(long, "double", "gene", texts, measure = k439Measure), "coregulation_layout")
    expect_true(all(layout13d$cells$more == 0L))
})

# The fixture's result with `n` tested pairs in each of the eight outer cells (copies of the cell's first pair, ranked 1..n, keys
# GENE0001...), the centre cell as it was: for the capacity and overflow at hundreds of molecules.
k439Large <- function(result, n) {
    centre <- "rna_none_protein_none"
    pairs <- result$pairs[result$pairs$tested %in% TRUE, ]
    made <- lapply(setdiff(integrationCoregulationCells()$cell, centre), function(cell) {
        rows <- pairs[rep(which(pairs$cell == cell)[[1L]], n), ]
        rows$pair_id <- sprintf("%s_%04d", cell, seq_len(n))
        rows$rank <- seq_len(n)
        rows$gene_key <- sprintf("GENE%04d", seq_len(n))
        rows
    })
    result$pairs <- rbind(do.call(rbind, made), pairs[pairs$cell == centre, ])
    result$counts$cells[setdiff(integrationCoregulationCells()$cell, centre)] <- n
    result
}

test_that("KIT-439 P2: at 100, 300 and 1000 molecules per cell the glyphs stop at the capacity and the rest is stated, inside the cell", {
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    base <- k439Result()
    # hand-computed per-cell capacities (see the capacity test): without labels 32 and 114; 8-character labels (9.2 mm) 4 and 20. At 1000
    # molecules the line "+ 9xx more not drawn" (the 4 digits of n bound its width: 21 characters, 24.15 mm) is wider than the single
    # cell's 23.07 mm, so its cell reserves one more text line (2.4 mm): without labels floor((21.53 - 2.4 + 1) / 5.4) = 3 rows of 8 = 24
    # B (VAL-1052): with labels the strongest genes are named and the next ones drawn without a name: single 2 named + 16 unnamed = 18
    # (8 glyphs per unlabelled row, 2 rows below one labelled row), double 10 named + 57 unnamed = 67 (the minimum share of 2 of the 4 labelled
    # rows; the 3 unlabelled rows below them hold 57); the same at 100, 300 and 1000 (the wrapped header at 1000 costs no glyph)
    expected <- function(preset, labels, n) {
        if (identical(preset, "single")) c(none = if (n >= 1000L) 24L else 32L, gene = 18L)[[labels]] else c(none = 114L, gene = 67L)[[labels]]
    }
    named <- function(preset, labels) if (!identical(labels, "gene")) 0L else if (identical(preset, "single")) 2L else 10L
    for (n in c(100L, 300L, 1000L)) {
        large <- k439Large(base, n)
        for (preset in c("single", "double")) for (labels in c("none", "gene")) {
            capacity <- expected(preset, labels, n)
            plot <- integrationCoregulationPlot(large, preset, labels, texts, measure = k439Measure)
            layout <- attr(plot, "coregulation_layout")
            outer <- layout$cells$cell != "rna_none_protein_none"
            info <- sprintf("%s %s n=%d", preset, labels, n)
            expect_true("labelled" %in% names(layout$placed))
            if (!"labelled" %in% names(layout$placed)) return(invisible())
            expect_true(all(layout$cells$capacity[outer] == capacity), info = info)
            expect_true(all(layout$cells$named[outer] == named(preset, labels)), info = info)
            expect_identical(sum(layout$placed$labelled), 8L * named(preset, labels), info = info)
            expect_identical(sum(!layout$placed$labelled), 8L * (min(n, capacity) - named(preset, labels)), info = info)
            if (identical(preset, "single") && n == 1000L) expect_true(all(layout$cells$header_extra[outer] == 2.4), info = info)
            expect_true(all(layout$cells$drawn[outer] == min(n, capacity)), info = info)
            expect_true(all(layout$cells$more[outer] == n - min(n, capacity)), info = info)
            shown <- grep("more not drawn", k439Labels(attr(plot, "coregulation_parts")$grid), value = TRUE)
            if (n > capacity) expect_true(all(shown == sprintf(texts[["cor_fig_more"]], n - capacity)) && length(shown) == 8L, info = info) else expect_length(shown, 0L)
            # every header line fits its cell (the glyph area's width is the cell less its two pads)
            lines <- unlist(strsplit(layout$cells$more_label[outer], "\n", fixed = TRUE))
            expect_true(all(k439Measure(lines) <= layout$inner[["width"]] + 1e-9), info = info)
            # every drawn glyph lies inside its own cell
            placed <- merge(layout$placed, layout$cells[, c("cell", "left", "top")], by = "cell")
            expect_true(all(placed$x >= placed$left & placed$x <= placed$left + layout$cell_width), info = info)
            expect_true(all(placed$y_rna <= placed$top & placed$y_protein >= placed$top - layout$cell_height), info = info)
        }
    }
})

test_that("KIT-439 P2: a wide overflow line is wrapped at the cell width and takes a text line from the cell's glyph area", {
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    wide <- function(labels) 1.5 * nchar(labels)   # "+ 76 more not drawn" is 28.5 mm, the single cell's glyph area 23.07 mm
    plot <- integrationCoregulationPlot(k439Large(k439Result(), 100L), "single", "none", texts, measure = wide)
    layout <- attr(plot, "coregulation_layout")
    outer <- layout$cells$cell != "rna_none_protein_none"
    expect_true(all(layout$cells$header_extra[outer] == 2.4))
    expect_true(all(grepl("\n", layout$cells$more_label[outer], fixed = TRUE)))
    lines <- unlist(strsplit(layout$cells$more_label[outer], "\n", fixed = TRUE))
    expect_true(all(wide(lines) <= layout$inner[["width"]] + 1e-9))
    # the glyph area is one text line shorter: floor((21.53 - 2.4 + 1) / 5.4) = 3 rows of 8 = 24 glyphs per cell
    expect_true(all(layout$cells$capacity[outer] == 24L))
    expect_true(all(layout$cells$more[outer] == 76L))
    grid_labels <- k439Labels(attr(plot, "coregulation_parts")$grid)
    expect_true(all(lines %in% grid_labels))
    # the first glyph row starts below the wrapped header (cell header 5 mm + 2.4 mm)
    placed <- merge(layout$placed, layout$cells[, c("cell", "top")], by = "cell")
    expect_true(all(placed$top - placed$y_rna >= 5 + 2.4 + 1.1 - 1e-9))
})

for (format in c("pdf", "png")) test_that(sprintf("KIT-439 P2: in the %s, text is 6 pt, glyph sides 2.2 mm and lines at least 0.5 pt as the device draws them", format), {
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    result <- k439Result()
    # What the device adds to what ggplot2 requests: the Cairo package's pdf draws text 0.5 pt larger, a circle 1 pt wider (radius + 0.5)
    # and a line of `lwd` as `lwd` points (R's devices: lwd / 96 inch = 0.75 pt); the layout takes these off for a pdf.
    pdf <- identical(format, "pdf")
    text_extra <- if (pdf) 0.5 else 0
    circle_extra_mm <- if (pdf) 1 / ggplot2::.pt else 0
    point_per_lwd <- if (pdf) 1 else 0.75
    for (preset in c("single", "double")) {
        parts <- attr(integrationCoregulationPlot(result, preset, "gene", integrationCoregulationTexts(), measure = k439Measure, format = format), "coregulation_parts")
        for (plot in parts[c("grid", "legend")]) {
            # geom text sizes are in mm: pt = size * .pt; theme text elements are in pt
            for (i in k439Layers(plot, "GeomText")) {
                drawn <- ggplot2::layer_data(plot, i)$size * ggplot2::.pt + text_extra
                expect_gte(min(drawn), 6 - 1e-9)
                expect_true(all(abs(drawn - c(6, 8)[match(round(drawn), c(6, 8))]) < 1e-6), info = "6 pt, or 8 pt for the centre count")
            }
            # the glyph and point strokes are lines too: stroke * .stroke / 2 is in lwd units
            for (i in k439Layers(plot, "GeomPoint")) {
                width <- ggplot2::layer_data(plot, i)$stroke * ggplot2::.stroke / 2 * point_per_lwd
                expect_gte(min(width), 0.5 - 1e-9)
                expect_equal(width, rep(0.4 * ggplot2::.stroke / 2 * 0.75, length(width)), tolerance = 1e-6)
            }
            # a glyph's drawn side: a circle is 0.75 and a square 0.6647 of the font size (size * .pt + stroke * .stroke / 2 points), and
            # the pdf device adds 1 pt to a circle's diameter
            for (i in k439Layers(plot, "GeomPoint")) {
                d <- ggplot2::layer_data(plot, i)
                circle <- d$shape == 21
                side <- (d$size + d$stroke * ggplot2::.stroke / 2 / ggplot2::.pt) * ifelse(circle, 0.75, 0.6647) + ifelse(circle, circle_extra_mm, 0)
                expect_gte(min(side), 2.2 - 1e-6)
                expect_equal(side, rep(2.2 * 1.01, length(side)), tolerance = 1e-6)
            }
            # line widths are in mm of ggplot2's scale: 1 mm = .pt lwd units
            for (i in c(k439Layers(plot, "GeomRect"), k439Layers(plot, "GeomSegment"))) {
                d <- ggplot2::layer_data(plot, i)
                width <- d[[intersect(c("linewidth", "size"), names(d))[[1L]]]]
                show <- is.finite(width) & width > 0
                expect_gte(min(width[show]) * ggplot2::.pt * point_per_lwd, 0.5)
                expect_equal(width[show] * ggplot2::.pt * point_per_lwd, rep(0.35 * ggplot2::.pt * 0.75, sum(show)), tolerance = 1e-6)
            }
        }
    }
})

for (format in c("pdf", "png")) test_that(sprintf("KIT-439 P2: a 13-character gene key in the %s device's font does not overlap its neighbours' labels", format), {
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    testthat::skip_if_not(isTRUE(capabilities("cairo")), "the png and pdf are both drawn on Cairo")
    result <- k439Result()
    result$pairs$gene_key <- sprintf("SAOUHSC_%05d", seq_len(nrow(result$pairs)))
    layout <- attr(integrationCoregulationPlot(result, "single", "gene", integrationCoregulationTexts(), format = format), "coregulation_layout")
    expect_true("labelled" %in% names(layout$placed))
    if (!"labelled" %in% names(layout$placed)) return(invisible())
    # the glyphs drawn without a name (B) have no label width: the labels are those of the named glyphs
    placed <- layout$placed[layout$placed$labelled, , drop = FALSE]
    expect_gt(nrow(placed), 0L)
    expect_true(all(nchar(placed$key) == 13L))
    own <- k439OwnWidth(unique(placed$key), format)
    expect_true(all(placed$label_width >= own[placed$key] - 1e-6))
    expect_true(is.character(layout$font) && nzchar(layout$font))
    g <- INTEGRATION_COREGULATION_GEOMETRY
    for (cell in unique(placed$cell)) {
        in_cell <- placed[placed$cell == cell, ]
        row <- layout$cells[layout$cells$cell == cell, ]
        expect_lte(nrow(in_cell), row$capacity)
        pitch_x <- max(g[["glyph"]], max(in_cell$label_width)) + g[["gap_x"]]
        expect_lte(nrow(in_cell), floor((layout$inner[["width"]] + g[["gap_x"]]) / pitch_x) *
            floor((layout$inner[["height"]] + g[["gap_y"]]) / (2 * g[["glyph"]] + g[["label_height"]] + g[["gap_y"]])))
        for (r in unique(in_cell$row_in_cell)) {
            line <- in_cell[in_cell$row_in_cell == r, ]
            line <- line[order(line$x), ]
            if (nrow(line) > 1L) {
                gap <- diff(line$x) - (line$label_width[-1L] + line$label_width[-nrow(line)]) / 2
                expect_true(all(gap >= g[["gap_x"]] - 1e-9), info = cell)
            }
        }
    }
})

# B (VAL-1052/VAL-1062): the strongest genes of a crowded cell are named, the next ones drawn without a name.
k439Gene13 <- function(result) {
    outer <- result$pairs$cell != "rna_none_protein_none"
    result$pairs$gene_key[outer] <- sprintf("SAOUHSC_%05d", seq_len(sum(outer)))
    result
}

test_that("KIT-439 B: a crowded cell names the strongest genes by the draw order and draws the next ones without a name (hand constants)", {
    expect_true(exists("integrationCoregulationBlock", mode = "function"))
    if (!exists("integrationCoregulationBlock", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    base <- k439Result()
    outer_cells <- setdiff(integrationCoregulationCells()$cell, "rna_none_protein_none")
    # named, unnamed, drawn per cell by hand (8-character keys 9.2 mm, 13-character keys 14.95 mm; the injected measure)
    cases <- list(list(single = c(2L, 16L), double = c(10L, 57L), long = FALSE), list(single = c(1L, 16L), double = c(6L, 57L), long = TRUE))
    for (n in c(100L, 300L, 1000L)) for (case in cases) for (preset in c("single", "double")) {
        large <- k439Large(base, n)
        if (case$long) large <- k439Gene13(large)
        plot <- integrationCoregulationPlot(large, preset, "gene", texts, measure = k439Measure)
        layout <- attr(plot, "coregulation_layout")
        expect_true("labelled" %in% names(layout$placed))
        if (!"labelled" %in% names(layout$placed)) return(invisible())
        info <- sprintf("%s n=%d long=%s", preset, n, case$long)
        want <- case[[preset]]
        for (cell in outer_cells) {
            row <- layout$cells[layout$cells$cell == cell, ]
            placed <- layout$placed[layout$placed$cell == cell, ]
            expect_identical(c(row$named, row$drawn - row$named, row$drawn, row$more), c(want[[1L]], want[[2L]], sum(want), n - sum(want)), info = paste(info, cell))
            # the named genes are the first by rank (the draw order), then the unnamed ones, in rank order
            expect_identical(placed$labelled, seq_len(nrow(placed)) <= want[[1L]], info = paste(info, cell))
            expect_identical(placed$pair_id, large$pairs$pair_id[large$pairs$cell == cell][seq_len(nrow(placed))], info = paste(info, cell))
            # the glyphs without a name are below the named block and inside the cell
            if (any(!placed$labelled)) expect_lt(max(placed$y_rna[!placed$labelled]), min(placed$y_label[placed$labelled]), label = info)
        }
        expect_length(grep("more not drawn", k439Labels(attr(plot, "coregulation_parts")$grid), value = TRUE), 8L)
    }
})

test_that("KIT-439 B: near the threshold a cell keeps its names and draws every gene (minimum share), and no label that fits is given up", {
    expect_true(exists("integrationCoregulationBlock", mode = "function"))
    if (!exists("integrationCoregulationBlock", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    base <- k439Result()
    # the fixture, single column, 6-character keys (6.9 mm): the cell of 8 names 6 and draws 2 (not 3 and 5)
    layout <- attr(integrationCoregulationPlot(base, "single", "gene", texts, measure = k439Measure), "coregulation_layout")
    row <- layout$cells[layout$cells$cell == "rna_up_protein_up", ]
    expect_identical(c(row$named, row$drawn - row$named), c(6L, 2L))
    # double column, 8-character keys: 20 are named when all fit; with 21 the cell names 15 and draws 6; with 22, 15 and 7
    for (case in list(c(20L, 20L, 0L), c(21L, 15L, 6L), c(22L, 15L, 7L))) {
        layout <- attr(integrationCoregulationPlot(k439Large(base, case[[1L]]), "double", "gene", texts, measure = k439Measure), "coregulation_layout")
        expect_true("labelled" %in% names(layout$placed))
        if (!"labelled" %in% names(layout$placed)) return(invisible())
        row <- layout$cells[layout$cells$cell == "rna_up_protein_up", ]
        expect_identical(c(row$named, row$drawn - row$named, row$more), c(case[[2L]], case[[3L]], 0L), info = case[[1L]])
    }
    # a key wider than the cell: no label fits, so there is no labelled block (and no reserved rows): 32 glyphs without a name
    wide <- function(labels) ifelse(grepl("^GENE", labels), 30, 1.15 * nchar(labels))
    layout <- attr(integrationCoregulationPlot(k439Large(base, 100L), "single", "gene", texts, measure = wide), "coregulation_layout")
    outer <- layout$cells$cell != "rna_none_protein_none"
    expect_true(all(layout$cells$named[outer] == 0L))
    expect_true(all(layout$cells$drawn[outer] == 32L))
    expect_true(all(layout$cells$more[outer] == 68L))
    expect_false(any(layout$placed$labelled))
    # the share is a minimum: with a share of 1 every labelled row is kept (single, 8-character keys: 2 rows of 2 named, 8 drawn without a name)
    full <- attr(integrationCoregulationPlot(k439Large(base, 100L), "single", "gene", texts, measure = k439Measure, label_share = 1), "coregulation_layout")
    expect_true(all(full$cells$named[full$cells$cell != "rna_none_protein_none"] == 4L))
    expect_identical(integrationCoregulationBlock(23.0666667, 21.5333333, rep(9.2, 100L), 1)$drawn, 12L)
})

# The content streams of a pdf as text, from its bytes (inflated here).
k439PdfStreams <- function(path) {
    bytes <- readBin(path, "raw", file.size(path))
    starts <- grepRaw("stream\r?\n", bytes, all = TRUE)
    ends <- grepRaw("endstream", bytes, all = TRUE)
    out <- character()
    for (start in starts) {
        end <- ends[ends > start][1L]
        if (is.na(end)) next
        body <- bytes[(start + (if (bytes[start + 6L] == as.raw(13L)) 8L else 7L)):(end - 1L)]
        text <- tryCatch(rawToChar(memDecompress(body, "gzip")), error = function(e) NULL, warning = function(w) NULL)
        if (!is.null(text)) out <- c(out, text)
    }
    out
}

test_that("KIT-439 P3: the png's pixel size is inches times dpi and the pdf's page box is the preset's width and height", {
    expect_true(exists("integrationCoregulationWriteFigure", mode = "function"))
    expect_true(exists("integrationCoregulationPlot", mode = "function"))
    if (!exists("integrationCoregulationWriteFigure", mode = "function") || !exists("integrationCoregulationPlot", mode = "function")) return(invisible())
    result <- k439Result()
    boxes <- list()
    for (preset in c("single", "double")) {
        size <- if (identical(preset, "single")) k439Single else k439Double
        png <- withr::local_tempfile(fileext = ".png")
        written <- integrationCoregulationWriteFigure(integrationCoregulationPlot(result, preset, "gene", integrationCoregulationTexts(),
            measure = k439Measure, format = "png"), png, "png")
        expect_true(file.exists(png))
        # the png is written by R's Cairo png device, the one its labels are measured on (not ggsave's default, ragg)
        if (isTRUE(capabilities("cairo"))) expect_identical(written$device, "grDevices::png (type = cairo, 600 dpi)")
        expect_true(all(abs(k439PngDim(png) - round(size / 25.4 * 600)) <= 1), info = preset)
        # the ACS bounds: 240 pt wide for one column, 504 pt for two, 660 pt high
        expect_lte(size[["width"]] / 25.4 * 72, if (identical(preset, "single")) 240 else 504)
        expect_lte(size[["height"]] / 25.4 * 72, 660)
        pdf <- withr::local_tempfile(fileext = ".pdf")
        written_pdf <- integrationCoregulationWriteFigure(integrationCoregulationPlot(result, preset, "gene", integrationCoregulationTexts(),
            measure = k439Measure, format = "pdf"), pdf, "pdf")
        expect_match(written_pdf$device, "^Cairo::CairoPDF \\(Cairo [0-9][0-9.-]*\\)$")
        boxes[[preset]] <- k439MediaBox(pdf)
    }
    testthat::skip_if(any(vapply(boxes, is.null, logical(1))), "the pdf's page box is not in plain bytes (object streams)")
    # the Cairo package's device keeps the page size in fractional points (R's cairo_pdf rounded it down to whole points)
    expect_lt(max(abs(unname(boxes$single[3:4]) - unname(k439Single / 25.4 * 72))), 0.05)
    expect_lt(max(abs(unname(boxes$double[3:4]) - unname(k439Double / 25.4 * 72))), 0.05)
})

test_that("KIT-439 P3: the pdf shows its text as whole strings at natural glyph advances, without per-glyph position corrections", {
    expect_true(exists("integrationCoregulationWriteFigure", mode = "function"))
    if (!exists("integrationCoregulationWriteFigure", mode = "function")) return(invisible())
    pdf <- withr::local_tempfile(fileext = ".pdf")
    integrationCoregulationWriteFigure(integrationCoregulationPlot(k439Result(), "double", "gene", integrationCoregulationTexts(), format = "pdf"), pdf, "pdf")
    streams <- k439PdfStreams(pdf)
    text <- streams[grepl("BT", streams, fixed = TRUE)]
    testthat::skip_if(!length(text), "the pdf's text is not in readable content streams")
    # R's cairo_pdf rounds each glyph's advance to a whole device unit and corrects it with a small number (under 100 thousandths of an em)
    # after nearly every glyph (339 of 352 in the first example figure); the Cairo package's device keeps the font's own advances: the
    # only numbers in its TJ arrays are the gaps between labels merged into one array (several hundred thousandths of an em)
    text <- paste(text, collapse = "\n")
    strings <- regmatches(text, gregexpr("\\((?:[^()\\\\]|\\\\.)*\\)", text, perl = TRUE))[[1L]]
    glyphs <- sum(nchar(strings) - 2L)
    numbers <- as.numeric(gsub("[()]", "", regmatches(text, gregexpr("\\)-?[0-9.]+\\(", text, perl = TRUE))[[1L]]))
    expect_gt(glyphs, 100L)
    expect_identical(sum(abs(numbers) < 100), 0L)
})

test_that("KIT-439 P4: the saved pdf embeds its fonts; without Cairo the pdf is refused with its sentence and the png still works", {
    expect_true(exists("integrationCoregulationWriteFigure", mode = "function"))
    if (!exists("integrationCoregulationWriteFigure", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    plot <- integrationCoregulationPlot(k439Result(), "double", "gene", texts, measure = k439Measure, format = "pdf")
    cat(sprintf("\nKIT-439 cairo capability: %s; cairo version: %s; Cairo package: %s\n", capabilities("cairo"), grDevices::grSoftVersion()[["cairo"]],
        as.character(utils::packageVersion("Cairo"))))
    pdf <- withr::local_tempfile(fileext = ".pdf")
    integrationCoregulationWriteFigure(plot, pdf, "pdf")
    bytes <- readBin(pdf, "raw", file.size(pdf))
    expect_gt(length(grepRaw("/FontFile[23]", bytes)), 0L)
    refused <- withr::local_tempfile(fileext = ".pdf")
    e <- tryCatch(integrationCoregulationWriteFigure(plot, refused, "pdf", cairo = FALSE), error = identity)
    expect_s3_class(e, "integration_coregulation_cairo")
    expect_s3_class(e, "integration_gui_refusal")
    expect_identical(conditionMessage(e), texts[["cor_fig_refusal_cairo"]])
    expect_false(file.exists(refused))
    png <- withr::local_tempfile(fileext = ".png")
    integrationCoregulationWriteFigure(integrationCoregulationPlot(k439Result(), "double", "gene", texts, measure = k439Measure, format = "png"), png, "png",
        cairo = FALSE)
    expect_gt(file.size(png), 0L)
})

test_that("KIT-439 P4: a plot is written only in the format it was laid out for", {
    expect_true(exists("integrationCoregulationWriteFigure", mode = "function"))
    if (!exists("integrationCoregulationWriteFigure", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    for (laid_out in c("pdf", "png")) {
        plot <- integrationCoregulationPlot(k439Result(), "single", "gene", texts, measure = k439Measure, format = laid_out)
        expect_identical(attr(plot, "coregulation_layout")$format, laid_out)
        other <- setdiff(c("pdf", "png"), laid_out)
        path <- withr::local_tempfile(fileext = paste0(".", other))
        expect_error(integrationCoregulationWriteFigure(plot, path, other), "laid out for", class = "integration_coregulation_format")
        expect_false(file.exists(path))
    }
})

test_that("KIT-439 P4: a refused pdf save leaves no publication pending, and the png save after it works", {
    expect_true(exists("integrationCoregulationSave", mode = "function"))
    if (!exists("integrationCoregulationSave", mode = "function")) return(invisible())
    project <- k439Project()
    texts <- integrationCoregulationTexts()
    reference <- getWorkflowStateReference(project$manager)
    e <- tryCatch(integrationCoregulationSave(project$manager, project$result, project$paths, "single", "gene", "pdf", cairo = FALSE,
        measure = k439Measure), error = identity)
    expect_s3_class(e, "integration_coregulation_cairo")
    expect_identical(conditionMessage(e), texts[["cor_fig_refusal_cairo"]])
    expect_null(project$manager$.context$snapshot$action_outputs[[reference$entity_id]])
    expect_no_error(assertWorkflowExportReady(project$manager))
    expect_false(dir.exists(file.path(project$paths$results_dir, "coregulation", "plots")) &&
        length(list.files(file.path(project$paths$results_dir, "coregulation", "plots"))) > 0L)
    # the options are checked before the publication too
    for (bad in list(list(preset = "triple"), list(labels = "all"), list(format = "svg"))) {
        e <- tryCatch(do.call(integrationCoregulationSave, c(list(project$manager, project$result, project$paths), bad, list(measure = k439Measure))),
            error = identity)
        expect_s3_class(e, "integration_coregulation_export")
        expect_identical(conditionMessage(e), texts[["cor_fig_refusal_option"]])
    }
    expect_null(project$manager$.context$snapshot$action_outputs[[reference$entity_id]])
    display <- integrationCoregulationSave(project$manager, project$result, project$paths, "single", "gene", "png", cairo = FALSE,
        measure = k439Measure)
    expect_true(file.exists(file.path(display$plots_dir, "coregulation_single_gene.png")))
})

test_that("KIT-439 P5 and P6: the save publishes the figure, the three tables and the legend; the pairs table holds each feature once", {
    expect_true(exists("integrationCoregulationSave", mode = "function"))
    if (!exists("integrationCoregulationSave", mode = "function")) return(invisible())
    project <- k439Project()
    result <- project$result
    texts <- integrationCoregulationTexts()
    display <- integrationCoregulationSave(project$manager, result, project$paths, "double", "gene", "png", measure = k439Measure)
    plots <- file.path(project$paths$results_dir, "coregulation", "plots")
    tables <- file.path(project$paths$results_dir, "coregulation", "tables")
    expect_identical(display$plots_dir, plots)
    expect_identical(display$tables_dir, tables)
    expect_setequal(list.files(plots), c("coregulation_double_gene.png", "coregulation_legend_double_gene_png.txt"))
    expect_setequal(list.files(tables), c("coregulation_pairs_double_gene_png.tsv", "coregulation_summary_double_gene_png.tsv", "coregulation_settings_double_gene_png.tsv"))
    expect_identical(display$figure, "coregulation_double_gene.png")
    expect_setequal(display$tables, c("coregulation_pairs_double_gene_png.tsv", "coregulation_summary_double_gene_png.tsv", "coregulation_settings_double_gene_png.tsv"))
    expect_identical(display$notice, sprintf(texts[["cor_fig_saved"]], plots, tables))
    expect_gt(file.size(file.path(plots, "coregulation_double_gene.png")), 0L)
    read <- function(name) utils::read.delim(file.path(tables, name), stringsAsFactors = FALSE, na.strings = "NA", quote = "", check.names = FALSE)
    # P6: one row per feature, once
    pairs <- read("coregulation_pairs_double_gene_png.tsv")
    expect_identical(nrow(pairs), nrow(result$features))
    expect_false(anyDuplicated(paste(pairs$layer, pairs$feature_id)) > 0L)
    expect_setequal(paste(pairs$layer, pairs$feature_id), paste(result$features$layer, result$features$feature_id))
    # oracle (a): the columns of the pairs table before B and C (99510b15) plus the declared addition `labelled`; no supplement column
    expect_identical(names(pairs), c("layer", "feature_id", "display_name", "class", "level", "pair_id", "gene_key", "log2fc", "p_value", "padj",
        "tested", "called", "direction", "pair_tested", "cell", "rank", "clamped", "drawn", "labelled"))
    expect_true(all(is.na(pairs$labelled[is.na(pairs$pair_id)])))
    # a drawn gene is labelled or not; where nothing is drawn it is NA; in this fixture (double, gene, no cell over its capacity) every drawn gene is named
    expect_true(all(pairs$labelled[pairs$drawn %in% TRUE] %in% TRUE))
    expect_true(all(is.na(pairs$labelled[!(pairs$drawn %in% TRUE)])))
    # tested pairs, counted on distinct pair_id, reproduce the cell counts
    tested <- pairs[!is.na(pairs$pair_id) & !is.na(pairs$cell), ]
    expect_identical(sort(unique(tested$pair_id)), sort(result$pairs$pair_id[result$pairs$tested]))
    cells <- integrationCoregulationCells()$cell
    distinct <- tested[!duplicated(tested$pair_id), ]
    expect_identical(as.integer(table(factor(distinct$cell, levels = cells))), unname(as.integer(result$counts$cells[cells])))
    # the pair's two rows carry the same cell, and each layer's own fold change
    two <- tested[tested$pair_id == tested$pair_id[[1L]], ]
    expect_identical(sort(two$layer), c("protein", "rna"))
    expect_identical(length(unique(two$cell)), 1L)
    first <- result$pairs[result$pairs$pair_id == tested$pair_id[[1L]], ]
    expect_equal(two$log2fc[two$layer == "rna"], first$rna_log2fc)
    expect_equal(two$p_value[two$layer == "protein"], first$protein_p)
    # drawn: the tested pairs drawn in the figure, none in the centre
    expect_true(all(tested$drawn[tested$cell != "rna_none_protein_none"]))
    expect_false(any(tested$drawn[tested$cell == "rna_none_protein_none"]))
    expect_true(all(is.na(pairs$drawn[is.na(pairs$pair_id)])))
    # the summary's cells, the settings and the legend
    summary <- read("coregulation_summary_double_gene_png.tsv")
    # oracle (b), read from the log of the base and the head runs (K439P-08): the pairs table without the declared column `labelled`, and the
    # summary table, for the fixture at double / gene / png, where no cell is over its labelled capacity
    cat(sprintf("\nKIT-439 ORACLE-B pairs=%s summary=%s\n", digest::digest(pairs[setdiff(names(pairs), "labelled")]), digest::digest(summary)))
    expect_true(all(c("set", "group", "item", "value") %in% names(summary)))
    in_cells <- summary[summary$set == "all" & summary$group == "cells", ]
    expect_identical(unname(as.integer(in_cells$value[match(cells, in_cells$item)])), unname(as.integer(result$counts$cells[cells])))
    expect_true(any(summary$group == "statistics" & summary$item == "pearson"))
    settings <- read("coregulation_settings_double_gene_png.tsv")
    value <- function(name) settings$value[settings$setting == name]
    expect_true(all(c("comparison", "alpha", "colour_limit", "colour_limit_source", "rna_manifest_sha256", "protein_manifest_sha256",
        "package_version", "preset", "labels", "label_share", "format", "font_family", "figure_device", "model_reference") %in% settings$setting))
    # oracle (a) for the settings table: the rows of 99510b15 in their order, plus `label_share` after `labels`; no supplement rows
    expect_identical(settings$setting, c("comparison", "comparison_protein_name", "expression", "weights", "higher_in", "than", "alpha",
        "alpha_source", "colour_limit", "colour_limit_source", "filter_active", "filter_factor", "filter_top_n", "filter_reason", "model_reference",
        paste0("rna_", c("omic", "view", "model", "formula", "tau", "threshold", "significance_method", "adjustment", "manifest_sha256")),
        paste0("protein_", c("omic", "view", "model", "formula", "tau", "threshold", "significance_method", "adjustment", "manifest_sha256")),
        "tested_pairs", "package_version", "preset", "size_mm", "labels", "label_share", "format", "font_family", "figure_device", "cairo_version",
        "pairs_drawn", "pairs_not_drawn"))
    expect_equal(as.numeric(value("label_share")), 0.5)
    expect_equal(as.numeric(value("alpha")), result$settings$alpha)
    expect_equal(as.numeric(value("colour_limit")), result$settings$colour_limit)
    expect_identical(value("rna_manifest_sha256"), result$settings$layers$rna$manifest_sha256)
    expect_identical(value("labels"), "gene")
    expect_true(nzchar(value("font_family")))
    if (isTRUE(capabilities("cairo"))) expect_identical(value("figure_device"), "grDevices::png (type = cairo, 600 dpi)")
    legend <- readLines(file.path(plots, "coregulation_legend_double_gene_png.txt"), warn = FALSE)
    expect_identical(legend[[1L]], "Legend for the figure of co- and anti-regulation of transcripts and proteins.")
    expect_true(any(grepl(integrationCoregulationSentences(result, texts)[["caption"]], legend, fixed = TRUE)))
    expect_true(any(grepl(texts[["cor_caveat_fdr"]], legend, fixed = TRUE)))
    expect_true(any(grepl(texts[["cor_caveat_mechanism"]], legend, fixed = TRUE)))
})

test_that("KIT-439 P7: two independent produces of the same settings give the same table bytes and identity; a changed alpha a new identity", {
    expect_true(exists("integrationCoregulationWriteExport", mode = "function"))
    expect_true(exists("integrationCoregulationExportIdentity", mode = "function"))
    if (!exists("integrationCoregulationWriteExport", mode = "function") || !exists("integrationCoregulationExportIdentity", mode = "function")) return(invisible())
    result <- k439Result()
    texts <- integrationCoregulationTexts()
    base <- withr::local_tempdir()
    produce <- function(name) {
        root <- file.path(base, name)
        plots <- file.path(root, "plots")
        tables <- file.path(root, "tables")
        dir.create(plots, recursive = TRUE)
        dir.create(tables)
        integrationCoregulationWriteExport(result, plots, tables, "single", "gene", "png", NULL, texts, cairo = TRUE, measure = k439Measure)
        list(plots = plots, tables = tables)
    }
    a <- produce("a")
    b <- produce("b")
    expect_identical(list.files(a$tables), list.files(b$tables))
    expect_identical(unname(tools::md5sum(file.path(a$tables, list.files(a$tables)))), unname(tools::md5sum(file.path(b$tables, list.files(b$tables)))))
    expect_identical(unname(tools::md5sum(file.path(a$plots, "coregulation_legend_single_gene_png.txt"))), unname(tools::md5sum(file.path(b$plots, "coregulation_legend_single_gene_png.txt"))))
    identity <- integrationCoregulationExportIdentity(result, "single", "gene", "png", NULL)
    expect_identical(identity, integrationCoregulationExportIdentity(result, "single", "gene", "png", NULL))
    expect_false(identical(identity, integrationCoregulationExportIdentity(k439Result(alpha = 0.01), "single", "gene", "png", NULL)))
    expect_false(identical(identity, integrationCoregulationExportIdentity(result, "double", "gene", "png", NULL)))
    expect_false(identical(identity, integrationCoregulationExportIdentity(result, "single", "gene", "png", list(entity_id = strrep("a", 64L)))))
})

test_that("KIT-439 P5: a save with the factor filter on writes the weights, the kept flag, the subset rows and the three filter sentences", {
    expect_true(exists("integrationCoregulationWriteExport", mode = "function"))
    if (!exists("integrationCoregulationWriteExport", mode = "function")) return(invisible())
    result <- k439Result(model = k436CoregulationModel(), factor = "Factor1", top_n = 5L)
    expect_true(result$settings$filter$active)
    texts <- integrationCoregulationTexts()
    base <- withr::local_tempdir()
    plots <- file.path(base, "plots")
    tables <- file.path(base, "tables")
    dir.create(plots)
    dir.create(tables)
    reference <- list(entity_id = strrep("b", 64L))
    integrationCoregulationWriteExport(result, plots, tables, "double", "none", "png", reference, texts, cairo = TRUE, measure = k439Measure)
    read <- function(name) utils::read.delim(file.path(tables, name), stringsAsFactors = FALSE, na.strings = "NA", quote = "", check.names = FALSE)
    pairs <- read("coregulation_pairs_double_none_png.tsv")
    expect_true(all(c("weight", "kept") %in% names(pairs)))
    expect_true(any(pairs$kept %in% TRUE) && any(pairs$kept %in% FALSE))
    summary <- read("coregulation_summary_double_none_png.tsv")
    expect_true(any(summary$set == "subset" & summary$group == "cells"))
    expect_true(any(summary$set == "subset" & summary$group == "weight_sign" & summary$item == "n"))
    settings <- read("coregulation_settings_double_none_png.tsv")
    expect_identical(settings$value[settings$setting == "filter_active"], "TRUE")
    expect_identical(settings$value[settings$setting == "model_reference"], reference$entity_id)
    legend <- readLines(file.path(plots, "coregulation_legend_double_none_png.txt"), warn = FALSE)
    sentences <- integrationCoregulationSentences(result, texts)
    for (key in c("subset", "weight_sign", "filter_limit")) expect_true(any(grepl(sentences[[key]], legend, fixed = TRUE)), info = key)
    # a second variant leaves the first one's description in place
    integrationCoregulationWriteExport(result, plots, tables, "single", "none", "png", reference, texts, cairo = TRUE, measure = k439Measure)
    expect_true(all(file.exists(file.path(tables, c("coregulation_pairs_double_none_png.tsv", "coregulation_pairs_single_none_png.tsv")))))
    expect_true(all(file.exists(file.path(plots, c("coregulation_legend_double_none_png.txt", "coregulation_legend_single_none_png.txt")))))
})

test_that("KIT-439 P5: a filter-on save without the model's reference is refused before anything is published", {
    expect_true(exists("integrationCoregulationSave", mode = "function"))
    if (!exists("integrationCoregulationSave", mode = "function")) return(invisible())
    project <- k439Project()
    texts <- integrationCoregulationTexts()
    result <- integrationCoregulation(integrationCoregulationLayers(project$manager), model = k436CoregulationModel(), factor = "Factor1", top_n = 5L)
    expect_true(result$settings$filter$active)
    reference <- getWorkflowStateReference(project$manager)
    e <- tryCatch(integrationCoregulationSave(project$manager, result, project$paths, "single", "gene", "png", model_reference = NULL,
        measure = k439Measure), error = identity)
    expect_s3_class(e, "integration_coregulation_export")
    expect_identical(conditionMessage(e), texts[["cor_fig_refusal_model"]])
    expect_null(project$manager$.context$snapshot$action_outputs[[reference$entity_id]])
    expect_false(dir.exists(file.path(project$paths$results_dir, "coregulation")))
    display <- integrationCoregulationSave(project$manager, result, project$paths, "single", "gene", "png",
        model_reference = list(entity_id = strrep("a", 64L)), measure = k439Measure)
    expect_true(file.exists(file.path(display$plots_dir, "coregulation_single_gene.png")))
})

test_that("KIT-439 P9: every new string is in the shared table under the cor_fig_ keys, and the block in the source is marked DRAFT", {
    texts <- integrationCoregulationTexts()
    keys <- grep("^cor_fig_", names(texts), value = TRUE)
    expect_gt(length(keys), 0L)
    if (!length(keys)) return(invisible())
    expect_false(anyDuplicated(names(texts)) > 0L)
    expect_true(all(nzchar(texts[keys])))
    gui <- integrationGuiTexts()
    expect_true(all(keys %in% names(gui)))
    expect_false(anyDuplicated(names(gui)) > 0L)
    source <- testthat::test_path("..", "..", "R", "utils_integration_coregulation.R")
    testthat::skip_if_not(file.exists(source), "the package source is not beside the tests")
    expect_true(any(grepl("KIT-439.*DRAFT WORDING FOR THE OWNER", readLines(source, warn = FALSE))))
})

# ---- C: the supplementary pages (VAL-1052/VAL-1062)
test_that("KIT-439 C: the pages draw every tested pair of the eight outer cells once, in rank order, as many per page as fit with their names (hand constants)", {
    expect_true(exists("integrationCoregulationPages", mode = "function"))
    if (!exists("integrationCoregulationPages", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    large <- k439Large(k439Result(), 100L)
    outer <- large$pairs$cell != "rna_none_protein_none"
    # the range line "Genes 1 to 100 of 100" is 24.15 mm in the single cell (23.07 mm): it wraps and takes 2.4 mm; 4 named genes per page and cell
    # (2 rows of 2), 24 unlabelled (3 rows of 8); in the double column it fits: 20 named per page and cell
    for (case in list(list("single", "gene", 25L, 4L), list("double", "gene", 5L, 20L))) {
        pages <- integrationCoregulationPages(large, case[[1L]], case[[2L]], texts, measure = k439Measure)
        info <- paste(case[1:2], collapse = " ")
        expect_identical(pages$n_pages, case[[3L]], info = info)
        expect_identical(pages$universe, 800L)
        expect_setequal(pages$pair_page$pair_id, large$pairs$pair_id[outer])
        expect_false(anyDuplicated(pages$pair_page$pair_id) > 0L)
        expect_identical(as.integer(table(factor(pages$pair_page$page, levels = seq_len(pages$n_pages)))[[1L]]), 8L * case[[4L]], info = info)
        # in rank order within a cell: a later rank is on the same page or a later one
        for (cell in setdiff(integrationCoregulationCells()$cell, "rna_none_protein_none")) {
            ids <- large$pairs$pair_id[large$pairs$cell == cell]
            expect_false(is.unsorted(pages$pair_page$page[match(ids, pages$pair_page$pair_id)]), info = paste(info, cell))
        }
        last <- pages$layouts[[pages$n_pages]]
        expect_true(all(last$cells$to[last$cells$cell != "rna_none_protein_none"] == 100L), info = info)
        expect_true(all(grepl("^Genes [0-9]+ to 100 of 100$", gsub("\n", " ", last$cells$more_label[last$cells$cell != "rna_none_protein_none"]))), info = info)
    }
    # with the factor filter on, the pages draw only the kept subset
    filtered <- k439Result(model = k436CoregulationModel(), factor = "Factor1", top_n = 5L)
    pages <- integrationCoregulationPages(filtered, "double", "gene", texts, measure = k439Measure)
    kept <- filtered$pairs$pair_id[filtered$pairs$tested %in% TRUE & filtered$pairs$kept %in% TRUE & filtered$pairs$cell != "rna_none_protein_none"]
    expect_setequal(pages$pair_page$pair_id, kept)
})

test_that("KIT-439 C: a name wider than the cell and a supplement over the page limit are refused before anything is written", {
    expect_true(exists("integrationCoregulationPages", mode = "function"))
    if (!exists("integrationCoregulationPages", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    large <- k439Large(k439Result(), 100L)
    wide <- function(labels) ifelse(grepl("^GENE", labels), 30, 1.15 * nchar(labels))
    e <- tryCatch(integrationCoregulationPages(large, "single", "gene", texts, measure = wide), error = identity)
    expect_s3_class(e, "integration_coregulation_supplement")
    expect_identical(conditionMessage(e), sprintf(texts[["cor_fig_refusal_supplement_wide"]], "GENE0001"))
    # the double column (54 mm) takes the same names
    expect_no_error(integrationCoregulationPages(large, "double", "gene", texts, measure = wide))
    e <- tryCatch(integrationCoregulationPages(large, "single", "gene", texts, measure = k439Measure, max_pages = 3L), error = identity)
    expect_s3_class(e, "integration_coregulation_supplement")
    expect_identical(conditionMessage(e), sprintf(texts[["cor_fig_refusal_supplement_cap"]], 3L))
    expect_identical(INTEGRATION_COREGULATION_SUPPLEMENT_MAX_PAGES, 300L)
    # through the save: refused before the folders are made and before the publication starts
    project <- k439Project()
    reference <- getWorkflowStateReference(project$manager)
    for (case in list(list(max_pages = 1L), list(cairo = FALSE))) {
        e <- tryCatch(do.call(integrationCoregulationSave, c(list(project$manager, project$result, project$paths, "single", "gene", "pdf",
            measure = k439Measure, supplement = TRUE), case)), error = identity)
        expect_s3_class(e, "integration_gui_refusal")
        expect_false(dir.exists(file.path(project$paths$results_dir, "coregulation")))
        expect_null(project$manager$.context$snapshot$action_outputs[[reference$entity_id]])
    }
    e <- tryCatch(integrationCoregulationSave(project$manager, project$result, project$paths, "single", "gene", "png", cairo = FALSE,
        measure = k439Measure, supplement = TRUE), error = identity)
    expect_s3_class(e, "integration_coregulation_cairo")
    expect_identical(conditionMessage(e), texts[["cor_fig_refusal_supplement_cairo"]])
    expect_false(dir.exists(file.path(project$paths$results_dir, "coregulation")))
})

test_that("KIT-439 C: the page line is clear of every other text on its page, in the single column's 13-character-wide layout and in the device's font", {
    expect_true(exists("integrationCoregulationPages", mode = "function"))
    if (!exists("integrationCoregulationPages", mode = "function")) return(invisible())
    texts <- integrationCoregulationTexts()
    large <- k439Large(k439Result(), 100L)
    overlap <- function(boxes, measure) {
        lines <- strsplit(boxes$label, "\n", fixed = TRUE)
        w <- vapply(lines, function(l) max(measure(l)), numeric(1))
        h <- 2.4 * lengths(lines)
        along <- ifelse(boxes$angle == 90, h, w)
        across <- ifelse(boxes$angle == 90, w, h)
        data.frame(part = boxes$part, label = boxes$label, x0 = boxes$x - along * boxes$hjust, x1 = boxes$x + along * (1 - boxes$hjust),
            y0 = boxes$y - across / 2, y1 = boxes$y + across / 2, stringsAsFactors = FALSE)
    }
    cases <- list(list(k439Measure, k439Measure))
    if (isTRUE(capabilities("cairo"))) cases[[2L]] <- list(NULL, function(x) k439OwnWidth(x, "pdf"))
    for (case in cases) for (preset in c("single", "double")) {
        pages <- integrationCoregulationPages(large, preset, "gene", texts, measure = case[[1L]])
        plot <- integrationCoregulationDraw(large, pages$layouts[[pages$n_pages]], preset, "gene", texts, pages$measure, "pdf",
            page = c(pages$n_pages, pages$n_pages))
        boxes <- attr(plot, "coregulation_text")
        expect_true(is.data.frame(boxes))
        if (!is.data.frame(boxes)) return(invisible())
        b <- overlap(boxes, case[[2L]])
        mine <- which(grepl("^Page [0-9]+ of [0-9]+$", b$label))
        expect_length(mine, 1L)
        others <- b[b$part == b$part[[mine]] & seq_len(nrow(b)) != mine, ]
        me <- b[mine, ]
        clash <- others$x0 < me$x1 & others$x1 > me$x0 & others$y0 < me$y1 & others$y1 > me$y0
        expect_false(any(clash), info = paste(preset, others$label[clash], collapse = "; "))
        expect_gte(me$x0, 0)
        # the page line is inside the page
        expect_lte(me$x1, pages$layouts[[1L]]$width_mm)
    }
})

test_that("KIT-439 C: a supplement save writes one multi-page pdf, records it in the tables and the legend, and changes the identity", {
    expect_true(exists("integrationCoregulationSave", mode = "function"))
    if (!exists("integrationCoregulationSave", mode = "function")) return(invisible())
    testthat::skip_if_not(isTRUE(capabilities("cairo")) && rlang::is_installed("Cairo"), "the supplementary pdf is written with the Cairo package")
    project <- k439Project()
    texts <- integrationCoregulationTexts()
    result <- project$result
    display <- integrationCoregulationSave(project$manager, result, project$paths, "single", "gene", "pdf", measure = k439Measure, supplement = TRUE)
    plots <- display$plots_dir
    expect_identical(display$supplement, "coregulation_supplement_single_gene_pdf.pdf")
    expect_identical(display$supplement, integrationCoregulationNames("single", "gene", "pdf")$supplement)
    expect_true(file.exists(file.path(plots, display$supplement)))
    expect_true(file.exists(file.path(plots, "coregulation_single_gene.pdf")))
    read <- function(name) utils::read.delim(file.path(display$tables_dir, name), stringsAsFactors = FALSE, na.strings = "NA", quote = "", check.names = FALSE)
    settings <- read("coregulation_settings_single_gene_pdf.tsv")
    value <- function(name) settings$value[settings$setting == name]
    expect_identical(value("supplement_file"), display$supplement)
    pages <- as.integer(value("supplement_pages"))
    expect_gte(pages, 2L)
    bytes <- readBin(file.path(plots, display$supplement), "raw", file.size(file.path(plots, display$supplement)))
    count <- length(grepRaw("/Type[[:space:]]*/Page[^s]", bytes, all = TRUE))
    testthat::skip_if(count == 0L, "the pdf's page objects are not in plain bytes")
    expect_identical(count, pages)
    features <- read("coregulation_pairs_single_gene_pdf.tsv")
    expect_true("supplement_page" %in% names(features))
    expect_true(all(features$supplement_page[features$cell != "rna_none_protein_none" & !is.na(features$cell)] %in% seq_len(pages)))
    expect_true(all(is.na(features$supplement_page[features$cell %in% "rna_none_protein_none" | is.na(features$pair_id)])))
    # the figure itself draws the first page's genes plus the ones without a name; the tables' `drawn` and `labelled` columns say which
    expect_true(any(features$labelled %in% FALSE))
    legend <- readLines(file.path(plots, "coregulation_legend_single_gene_pdf.txt"), warn = FALSE)
    expect_true(any(grepl(display$supplement, legend, fixed = TRUE)))
    expect_true(any(grepl(sprintf(texts[["cor_fig_legend_ranked"]], 2L), legend, fixed = TRUE)))
    # the identity holds the flag and the share
    a <- integrationCoregulationExportIdentity(result, "single", "gene", "pdf", NULL)
    expect_false(identical(a, integrationCoregulationExportIdentity(result, "single", "gene", "pdf", NULL, supplement = TRUE)))
    expect_false(identical(a, integrationCoregulationExportIdentity(result, "single", "gene", "pdf", NULL, label_share = 1)))
    expect_identical(a, integrationCoregulationExportIdentity(result, "single", "gene", "pdf", NULL, 0.5, FALSE))
})

test_that("KIT-439 C: the supplement is always labelled, whatever the figure's gene-name setting; the memoiser takes empty and NA texts", {
    expect_true(exists("integrationCoregulationMemoise", mode = "function"))
    if (!exists("integrationCoregulationMemoise", mode = "function")) return(invisible())
    memo <- integrationCoregulationMemoise(function(x) 1.15 * nchar(x))
    expect_equal(memo(c("", "ab", "", "ab")), c(0, 2.3, 0, 2.3))
    expect_length(memo(NA_character_), 1L)
    testthat::skip_if_not(isTRUE(capabilities("cairo")) && rlang::is_installed("Cairo"), "the supplementary pdf is written with the Cairo package")
    project <- k439Project()
    texts <- integrationCoregulationTexts()
    # the fixture's cell of 8 needs two labelled pages (6 named per page, K439 hand constants), and one page if it were drawn without names (32 per cell)
    labelled <- integrationCoregulationPages(project$result, "single", "gene", texts, measure = k439Measure)$n_pages
    expect_gte(labelled, 2L)
    display <- integrationCoregulationSave(project$manager, project$result, project$paths, "single", "none", "pdf", measure = k439Measure, supplement = TRUE)
    settings <- utils::read.delim(file.path(display$tables_dir, "coregulation_settings_single_none_pdf.tsv"), stringsAsFactors = FALSE, quote = "")
    expect_identical(as.integer(settings$value[settings$setting == "supplement_pages"]), labelled)
    bytes <- readBin(file.path(display$plots_dir, display$supplement), "raw", file.size(file.path(display$plots_dir, display$supplement)))
    count <- length(grepRaw("/Type[[:space:]]*/Page[^s]", bytes, all = TRUE))
    testthat::skip_if(count == 0L, "the pdf's page objects are not in plain bytes")
    expect_identical(count, labelled)
})
