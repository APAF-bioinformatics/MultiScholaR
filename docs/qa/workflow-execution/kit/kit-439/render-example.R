# KIT-439 P8: renders the static co-/anti-regulation figure from the shared synthetic fixture (helper-kit436-coregulation.R) in
# both presets, both gene-label settings and both formats, one example with 13-character locus tags, and one save through the
# publication path; and records the checks the owner and the audit need (page boxes, png pixels, embedded fonts by `pdffonts`).
# Run by the run-tests `scripts` field after `R CMD INSTALL` from the package root: `Rscript <this file> [out]`.
# Synthetic data only; the files are .pdf, .png, .tsv and .txt under `out`.

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else file.path("out", "kit439")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ns <- asNamespace("MultiScholaR")
env <- new.env(parent = ns)
sys.source(file.path("tests", "testthat", "helper-kit436-coregulation.R"), envir = env)

cat(sprintf("capabilities(cairo) = %s; cairo version = %s\n", capabilities("cairo"), tryCatch(grSoftVersion()[["cairo"]], error = function(e) NA)))
cat(sprintf("ragg installed = %s; bitmapType = %s\n", requireNamespace("ragg", quietly = TRUE), getOption("bitmapType")))
cat(sprintf("Cairo package version = %s\n", as.character(utils::packageVersion("Cairo"))))
cat("ggsave png device: "); print(tryCatch(ggplot2:::plot_dev(NULL, "x.png", dpi = 600), error = function(e) conditionMessage(e)))
cat(sprintf("fc-match sans: %s\n", tryCatch(system2("fc-match", "sans", stdout = TRUE), error = function(e) "unavailable")))

layers <- env$k436CoregulationLayers()
result <- ns$integrationCoregulation(layers)
long <- result
long$pairs$gene_key <- sprintf("SAOUHSC_%05d", seq_len(nrow(long$pairs)))
texts <- ns$integrationCoregulationTexts()

checks <- data.frame(file = character(), check = character(), value = character(), ok = logical(), stringsAsFactors = FALSE)
note <- function(file, check, value, ok) {
    checks[nrow(checks) + 1L, ] <<- list(file, check, as.character(value), ok)
    cat(sprintf("%s | %s | %s | %s\n", file, check, value, ok))
}
media_box <- function(path) {
    hit <- grepRaw("/MediaBox *\\[[^]]*\\]", readBin(path, "raw", file.size(path)), value = TRUE)
    if (!length(hit)) return(NULL)
    numbers <- strsplit(trimws(gsub("[^0-9. ]", " ", rawToChar(hit))), " +")[[1L]]
    as.numeric(numbers[nzchar(numbers)])
}
png_dim <- function(path) {
    bytes <- as.integer(readBin(path, "raw", 24L))
    c(sum(bytes[17:20] * 256^(3:0)), sum(bytes[21:24] * 256^(3:0)))
}
pdf_all <- function(path) {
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
    gsub("\\s+", " ", paste(out, collapse = " "))
}
pdf_geometry <- function(path, name, expect_circles = TRUE) {
    flat <- pdf_all(path)
    number <- "-?[0-9.]+"
    circles <- regmatches(flat, gregexpr(sprintf("%s %s m (?:%s ){6}c (?:%s ){6}c B", number, number, number, number), flat, perl = TRUE))[[1L]]
    diameters <- vapply(circles, function(circle) {
        x <- as.numeric(strsplit(trimws(gsub("[a-zA-Z]", " ", circle)), " +")[[1L]])[c(TRUE, FALSE)]
        diff(range(x))
    }, numeric(1))
    want <- 2.2 * 1.01 / 25.4 * 72
    note(name, sprintf("glyph circles (path width, pt; designed %.3f, 2.22 mm)", want), sprintf("%d circles, %.3f to %.3f", length(diameters),
        if (length(diameters)) min(diameters) else NA, if (length(diameters)) max(diameters) else NA),
        # decided (K439R-01): no circle matched in a pdf whose layout draws a called glyph is a failure, not "not decided"
        if (length(diameters)) all(abs(diameters - want) < 0.05) else !expect_circles)
    widths <- regmatches(flat, gregexpr(sprintf("(?:%s ){3}RG %s w", number, number), flat, perl = TRUE))[[1L]]
    widths <- widths[!grepl("^1 1 1 RG", widths)]
    values <- unique(round(as.numeric(sub(".* RG ([0-9.]+) w$", "\\1", widths)), 3))
    note(name, "line widths of strokes (pt; designed 0.567 glyph outlines, 0.747 other lines; none below 0.5)", paste(sort(values), collapse = " "),
        length(values) > 0L && all(values >= 0.5) && all(abs(values - 0.567) < 0.01 | abs(values - 0.747) < 0.01))
}
pdf_text <- function(path) {
    bytes <- readBin(path, "raw", file.size(path))
    starts <- grepRaw("stream\r?\n", bytes, all = TRUE)
    ends <- grepRaw("endstream", bytes, all = TRUE)
    out <- character()
    for (start in starts) {
        end <- ends[ends > start][1L]
        if (is.na(end)) next
        body <- bytes[(start + (if (bytes[start + 6L] == as.raw(13L)) 8L else 7L)):(end - 1L)]
        text <- tryCatch(rawToChar(memDecompress(body, "gzip")), error = function(e) NULL, warning = function(w) NULL)
        if (!is.null(text) && grepl("BT", text, fixed = TRUE)) out <- c(out, text)
    }
    out
}
size_mm <- list(single = c(84, 120), double = c(177, 150))
check_file <- function(path, preset, expect_circles = TRUE) {
    name <- basename(path)
    if (grepl("\\.pdf$", name)) {
        bytes <- readBin(path, "raw", file.size(path))
        note(name, "font programs embedded (/FontFile2 or /FontFile3 in the bytes)", length(grepRaw("/FontFile[23]", bytes)) > 0L,
            length(grepRaw("/FontFile[23]", bytes)) > 0L)
        box <- media_box(path)
        if (is.null(box)) note(name, "page box", "not in plain bytes", NA) else {
            want <- size_mm[[preset]] / 25.4 * 72
            note(name, "page box (pt) against the preset", paste(round(box[3:4], 2), collapse = " x "), all(abs(box[3:4] - want) < 0.05))  # the Cairo package's pdf device keeps fractional points
        }
        shown <- pdf_text(path)
        if (!length(shown)) note(name, "text operators", "not readable", NA) else {
            joined <- paste(shown, collapse = "\n")
            strings <- regmatches(joined, gregexpr("\\((?:[^()\\\\]|\\\\.)*\\)", joined, perl = TRUE))[[1L]]
            glyphs <- sum(nchar(strings) - 2L)
            corrections <- length(gregexpr("\\)-?[0-9.]+\\(", joined, perl = TRUE)[[1L]])
            numbers <- as.numeric(gsub("[()]", "", regmatches(joined, gregexpr("\\)-?[0-9.]+\\(", joined, perl = TRUE))[[1L]]))
            note(name, "glyph advance corrections (|n| < 100 thousandths of an em) in the shown text (R's cairo_pdf: 339 of 352 glyphs; expected 0)",
                sprintf("%d (of %d glyphs; %d larger numbers are gaps between labels)", sum(abs(numbers) < 100), glyphs, sum(abs(numbers) >= 100)),
                glyphs > 100L && sum(abs(numbers) < 100) == 0L)
            # what the device draws (O439-01): text sizes 6 and 8, glyph circles 2.22 mm across, glyph outlines 0.567 pt, other lines 0.747 pt
            flat <- gsub("\\s+", " ", joined)
            sizes <- unique(round(as.numeric(c(sub(" 0 0 -.*", "", regmatches(flat, gregexpr("[0-9.]+ 0 0 -[0-9.]+ -?[0-9.]+ -?[0-9.]+ Tm", flat))[[1L]]),
                sub("^0 -([0-9.]+) .*", "\\1", regmatches(flat, gregexpr("0 -[0-9.]+ -[0-9.]+ 0 -?[0-9.]+ -?[0-9.]+ Tm", flat))[[1L]]))), 3))
            note(name, "text sizes in the text matrices (pt; asked 6 and 8)", paste(sort(sizes), collapse = " "), length(sizes) > 0L && all(sizes %in% c(6, 8)))
        }
        pdf_geometry(path, name, expect_circles)
        names_found <- unique(vapply(grepRaw("/BaseFont */[A-Za-z0-9+_-]+", bytes, all = TRUE, value = TRUE), rawToChar, ""))
        note(name, "font names in the pdf (/BaseFont)", paste(names_found, collapse = " "), if (length(names_found)) TRUE else NA)
        if (nzchar(Sys.which("pdffonts"))) {
            listing <- suppressWarnings(system2("pdffonts", shQuote(path), stdout = TRUE, stderr = TRUE))
            writeLines(listing, sub("\\.pdf$", ".pdffonts.txt", path))
            body <- listing[-(1:2)]
            embedded <- vapply(body, function(line) {
                tokens <- strsplit(trimws(line), "\\s+")[[1L]]
                tokens[[length(tokens) - 4L]]
            }, "")
            note(name, "pdffonts: every font embedded", paste(length(body), "fonts"), length(body) > 0L && all(embedded == "yes"))
        } else note(name, "pdffonts", "not installed", NA)
    } else if (grepl("\\.png$", name)) {
        dim <- png_dim(path)
        want <- round(size_mm[[preset]] / 25.4 * 600)
        note(name, "png pixels against inches x 600 dpi", paste(dim, collapse = " x "), all(abs(dim - want) <= 1))
    }
}

# The gap between neighbouring labels in a png, against the design minimum (gap_x, 0.6 mm): the gap the layout models from the labels'
# measured widths, and the gap in the png's own pixels: the run of white that contains the predicted boundary between two
# neighbouring labels (midway between their ends), in the label band of their row (+-1.5 mm, which takes in descenders); ink is any
# pixel darker than 0.78. A boundary on ink is a gap of 0. NA (not decided) where no row holds two labels.
label_gap <- function(path, layout) {
    minimum <- ns$INTEGRATION_COREGULATION_GEOMETRY[["gap_x"]]
    placed <- layout$placed[layout$placed$labelled, , drop = FALSE]
    rows <- split(placed, paste(placed$cell, placed$row_in_cell))
    modelled <- unlist(lapply(rows, function(line) {
        line <- line[order(line$x), ]
        if (nrow(line) > 1L) diff(line$x) - (line$label_width[-1L] + line$label_width[-nrow(line)]) / 2
    }))
    model <- if (length(modelled)) min(modelled) else NA_real_
    note(basename(path), "label gap in the model (mm; design minimum 0.6)", if (is.na(model)) "no row with two labels" else sprintf("%.3f", model),
        if (is.na(model)) NA else model >= minimum - 1e-9)
    ink <- tryCatch({
        if (!rlang::is_installed("png")) stop("the png package is not installed")
        image <- png::readPNG(path)
        per_mm <- 600 / 25.4
        gaps <- unlist(lapply(rows, function(line) {
            line <- line[order(line$x), ]
            if (nrow(line) < 2L) return(NULL)
            band <- round((layout$grid_height_mm - line$y_label[[1L]] + c(-1.5, 1.5)) * per_mm)
            band <- max(1L, band[[1L]]):min(dim(image)[[1L]], band[[2L]])
            dark <- apply(image[band, , seq_len(min(3L, dim(image)[[3L]])), drop = FALSE], 2L, function(column) any(column < 0.78))
            vapply(seq_len(nrow(line) - 1L), function(i) {
                boundary <- ((line$x[[i]] + line$label_width[[i]] / 2) + (line$x[[i + 1L]] - line$label_width[[i + 1L]] / 2)) / 2
                at <- round(boundary * per_mm)
                if (dark[[at]]) return(0)
                left <- at
                while (left > 1L && !dark[[left - 1L]]) left <- left - 1L
                right <- at
                while (right < length(dark) && !dark[[right + 1L]]) right <- right + 1L
                (right - left + 1L) / per_mm
            }, numeric(1))
        }))
        if (length(gaps)) min(gaps) else NA_real_
    }, error = function(e) NA_real_)
    note(basename(path), "label gap in the png's ink (mm; design minimum 0.6)", if (is.na(ink)) "not measured or no row with two labels" else sprintf("%.3f", ink),
        if (is.na(ink)) NA else ink >= minimum - 1e-9)
}

for (preset in c("single", "double")) for (labels in c("gene", "none")) for (format in c("pdf", "png")) {
    path <- file.path(out, sprintf("example_%s_%s.%s", preset, labels, format))
    plot <- ns$integrationCoregulationPlot(result, preset, labels, texts, format = format)
    ns$integrationCoregulationWriteFigure(plot, path, format)
    check_file(path, preset)
    if (identical(format, "png") && identical(labels, "gene")) label_gap(path, attr(plot, "coregulation_layout"))
}
for (preset in c("single", "double")) for (format in c("pdf", "png")) {
    path <- file.path(out, sprintf("example13_%s_gene.%s", preset, format))
    plot <- ns$integrationCoregulationPlot(long, preset, "gene", texts, format = format)
    ns$integrationCoregulationWriteFigure(plot, path, format)
    check_file(path, preset)
    layout <- attr(plot, "coregulation_layout")
    font <- if (identical(format, "pdf")) ns$integrationCoregulationFontFamily(path) else "the png's Cairo device"
    note(basename(path), "13-character keys: cells over capacity (the glyphs not drawn)", paste(sum(layout$cells$more), "genes;", font), TRUE)
    if (identical(format, "png")) label_gap(path, layout)
}

# Hundreds of molecules per cell (owner question, 2026-12-17): synthetic copies of the fixture's pairs, n per outer cell (100, 300, 1000);
# what is drawn per cell and per page, and what is hidden, at both presets without labels, with 8-character and 13-character labels.
large <- function(n, key) {
    centre <- "rna_none_protein_none"
    pairs <- result$pairs[result$pairs$tested %in% TRUE, ]
    outer <- setdiff(ns$integrationCoregulationCells()$cell, centre)
    made <- lapply(outer, function(cell) {
        rows <- pairs[rep(which(pairs$cell == cell)[[1L]], n), ]
        rows$pair_id <- sprintf("%s_%04d", cell, seq_len(n))
        rows$rank <- seq_len(n)
        rows$gene_key <- sprintf(key, seq_len(n))
        rows
    })
    out <- result
    out$pairs <- rbind(do.call(rbind, made), pairs[pairs$cell == centre, ])
    out$counts$cells[outer] <- n
    out
}
scale <- data.frame()
for (n in c(100L, 300L, 1000L)) for (preset in c("single", "double")) for (labels in c("none", "gene8", "gene13")) for (format in c("png", "pdf")) {
    key <- if (identical(labels, "gene13")) "SAOUHSC_%05d" else "GENE%04d"
    plot <- ns$integrationCoregulationPlot(large(n, key), preset, sub("[0-9]+$", "", labels), texts, format = format)
    layout <- attr(plot, "coregulation_layout")
    outer <- layout$cells$cell != "rna_none_protein_none"
    drawn <- sum(layout$cells$drawn[outer])
    scale <- rbind(scale, data.frame(preset = preset, labels = labels, format = format, per_cell = n, capacity_per_cell = layout$cells$capacity[outer][[1L]],
        named_per_cell = layout$cells$named[outer][[1L]], unnamed_per_cell = layout$cells$drawn[outer][[1L]] - layout$cells$named[outer][[1L]],
        hidden_per_cell = layout$cells$more[outer][[1L]], page_total = n * sum(outer), page_drawn = drawn,
        fraction_hidden = round(1 - drawn / (n * sum(outer)), 4)))
    if (!identical(labels, "gene13")) {
        path <- file.path(out, sprintf("scale_%s_%s_n%d.%s", preset, labels, n, format))
        ns$integrationCoregulationWriteFigure(plot, path, format)
        check_file(path, preset)
        if (identical(format, "pdf")) {
            # the overflow lines measured on the pdf device must fit the cell and the page (O439-02)
            lines <- unlist(strsplit(layout$cells$more_label[layout$cells$more > 0L], "\n", fixed = TRUE))
            wide <- if (length(lines)) ns$integrationCoregulationTextWidth(lines, size = ns$integrationCoregulationTextSize("pdf"), format = "pdf") else 0
            note(basename(path), sprintf("overflow lines on the pdf device: widest (mm) against the cell's glyph area (%.2f mm); %d wrapped cells",
                layout$inner[["width"]], sum(layout$cells$header_extra > 0)), sprintf("%.2f", max(wide)), max(wide) <= layout$inner[["width"]] + 1e-9)
        }
    }
}
utils::write.table(scale, file.path(out, "scale.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(scale)

# A cell just over the labelled capacity (B): double column, 21 genes of 8-character keys in each outer cell.
near <- large(21L, "GENE%04d")
for (format in c("pdf", "png")) {
    path <- file.path(out, sprintf("example_nearthreshold_double_gene_n21.%s", format))
    plot <- ns$integrationCoregulationPlot(near, "double", "gene", texts, format = format)
    ns$integrationCoregulationWriteFigure(plot, path, format)
    check_file(path, "double")
    layout <- attr(plot, "coregulation_layout")
    note(basename(path), "cell of 21: named + drawn without a name", sprintf("%d + %d", layout$cells$named[[1L]], layout$cells$drawn[[1L]] - layout$cells$named[[1L]]), TRUE)
}

# The supplementary multi-page pdf (C): single column, 100 genes of 8-character keys per outer cell; double column, 300 per cell. Timed.
for (case in list(list("single", 100L), list("double", 300L))) {
    preset <- case[[1L]]
    big <- large(case[[2L]], "GENE%04d")
    path <- file.path(out, sprintf("supplement_%s_gene8_n%d.pdf", preset, case[[2L]]))
    took <- system.time({
        pages <- ns$integrationCoregulationPages(big, preset, "gene", texts)
        ns$integrationCoregulationWriteSupplement(big, pages, path, preset, "gene", texts)
    })[["elapsed"]]
    check_file(path, preset)
    counted <- length(grepRaw("/Type[[:space:]]*/Page[^s]", readBin(path, "raw", file.size(path)), all = TRUE))
    note(basename(path), "supplement: pages in the pdf against the layout's pages", sprintf("%d against %d", counted, pages$n_pages),
        if (counted == 0L) NA else counted == pages$n_pages)
    note(basename(path), "supplement: genes drawn once each (of the eight outer cells)", sprintf("%d of %d", length(unique(pages$pair_page$pair_id)), pages$universe),
        length(unique(pages$pair_page$pair_id)) == pages$universe && !anyDuplicated(pages$pair_page$pair_id))
    note(basename(path), "supplement: seconds in all and per page (layout and writing; the page cap is set from this)",
        sprintf("%.1f s, %.3f s per page, %d pages", took, took / pages$n_pages, pages$n_pages), TRUE)
}

# One save through the publication path, as the Figure 6 ticket and the Save button call it.
root <- tempfile("k439-")
dir.create(root)
imported <- env$k436CoregulationImport(root, layers, env = environment())
dir.create(file.path(root, "scripts"))
saved <- ns$integrationCoregulationSave(imported$manager, ns$integrationCoregulation(ns$integrationCoregulationLayers(imported$manager)),
    list(results_dir = file.path(out, "saved"), source_dir = file.path(root, "scripts")), "double", "gene", "pdf", supplement = TRUE)
cat(saved$notice, "\n")
check_file(file.path(saved$plots_dir, saved$figure), "double")
check_file(file.path(saved$plots_dir, saved$supplement), "double")
note(saved$figure, "saved files", paste(c(list.files(saved$plots_dir), list.files(saved$tables_dir)), collapse = ", "), TRUE)
ns$closeWorkflowStateOwner(imported$manager)

utils::write.table(checks, file.path(out, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
failed <- which(checks$ok %in% FALSE)
cat(sprintf("%d checks, %d failed, %d not decided\n", nrow(checks), length(failed), sum(is.na(checks$ok))))
if (length(failed)) quit(status = 1L)
