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
size_mm <- list(single = c(84, 120), double = c(177, 150))
check_file <- function(path, preset) {
    name <- basename(path)
    if (grepl("\\.pdf$", name)) {
        bytes <- readBin(path, "raw", file.size(path))
        note(name, "font programs embedded (/FontFile2 or /FontFile3 in the bytes)", length(grepRaw("/FontFile[23]", bytes)) > 0L,
            length(grepRaw("/FontFile[23]", bytes)) > 0L)
        box <- media_box(path)
        if (is.null(box)) note(name, "page box", "not in plain bytes", NA) else {
            want <- size_mm[[preset]] / 25.4 * 72
            note(name, "page box (pt) against the preset", paste(round(box[3:4], 2), collapse = " x "), all(abs(box[3:4] - want) < 1))  # cairo writes whole points
        }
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

# The gap between neighbouring 13-character labels in a png, against the design minimum (gap_x, 0.6 mm): the gap the layout
# models from the labels' measured widths, and the gap in the png's own pixels (the widest run of white between two
# neighbouring labels' centres, in the label band of their row; ink is any pixel darker than 0.78).
label_gap <- function(path, layout, preset) {
    minimum <- ns$INTEGRATION_COREGULATION_GEOMETRY[["gap_x"]]
    placed <- layout$placed
    rows <- split(placed, paste(placed$cell, placed$row_in_cell))
    model <- suppressWarnings(min(unlist(lapply(rows, function(line) {
        line <- line[order(line$x), ]
        if (nrow(line) > 1L) diff(line$x) - (line$label_width[-1L] + line$label_width[-nrow(line)]) / 2
    }))))
    note(basename(path), "label gap in the model (mm; design minimum 0.6)", sprintf("%.3f", model), model >= minimum - 1e-9)
    ink <- tryCatch({
        if (!rlang::is_installed("png")) stop("the png package is not installed")
        image <- png::readPNG(path)
        per_mm <- 600 / 25.4
        gaps <- unlist(lapply(rows, function(line) {
            line <- line[order(line$x), ]
            if (nrow(line) < 2L) return(NULL)
            band <- round((layout$grid_height_mm - line$y_label[[1L]] + c(-1, 1)) * per_mm)
            band <- max(1L, band[[1L]]):min(dim(image)[[1L]], band[[2L]])
            dark <- apply(image[band, , seq_len(min(3L, dim(image)[[3L]])), drop = FALSE], 2L, function(column) any(column < 0.78))
            vapply(seq_len(nrow(line) - 1L), function(i) {
                from <- round(line$x[[i]] * per_mm)
                to <- round(line$x[[i + 1L]] * per_mm)
                white <- rle(!dark[from:to])
                if (any(white$values)) max(white$lengths[white$values]) / per_mm else 0
            }, numeric(1))
        }))
        min(gaps)
    }, error = function(e) NA_real_)
    note(basename(path), "label gap in the png's ink (mm; design minimum 0.6)", if (is.na(ink)) "not measured" else sprintf("%.3f", ink),
        if (is.na(ink)) NA else ink >= minimum - 1e-9)
}

for (preset in c("single", "double")) for (labels in c("gene", "none")) for (format in c("pdf", "png")) {
    path <- file.path(out, sprintf("example_%s_%s.%s", preset, labels, format))
    ns$integrationCoregulationWriteFigure(ns$integrationCoregulationPlot(result, preset, labels, texts, format = format), path, format)
    check_file(path, preset)
}
for (preset in c("single", "double")) for (format in c("pdf", "png")) {
    path <- file.path(out, sprintf("example13_%s_gene.%s", preset, format))
    plot <- ns$integrationCoregulationPlot(long, preset, "gene", texts, format = format)
    ns$integrationCoregulationWriteFigure(plot, path, format)
    check_file(path, preset)
    layout <- attr(plot, "coregulation_layout")
    font <- if (identical(format, "pdf")) ns$integrationCoregulationFontFamily(path) else "the png's Cairo device"
    note(basename(path), "13-character keys: cells over capacity (the glyphs not drawn)", paste(sum(layout$cells$more), "genes;", font), TRUE)
    if (identical(format, "png")) label_gap(path, layout, preset)
}

# One save through the publication path, as the Figure 6 ticket and the Save button call it.
root <- tempfile("k439-")
dir.create(root)
imported <- env$k436CoregulationImport(root, layers, env = environment())
dir.create(file.path(root, "scripts"))
saved <- ns$integrationCoregulationSave(imported$manager, ns$integrationCoregulation(ns$integrationCoregulationLayers(imported$manager)),
    list(results_dir = file.path(out, "saved"), source_dir = file.path(root, "scripts")), "double", "gene", "pdf")
cat(saved$notice, "\n")
check_file(file.path(saved$plots_dir, saved$figure), "double")
note(saved$figure, "saved files", paste(c(list.files(saved$plots_dir), list.files(saved$tables_dir)), collapse = ", "), TRUE)
ns$closeWorkflowStateOwner(imported$manager)

utils::write.table(checks, file.path(out, "checks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
failed <- which(checks$ok %in% FALSE)
cat(sprintf("%d checks, %d failed, %d not decided\n", nrow(checks), length(failed), sum(is.na(checks$ok))))
if (length(failed)) quit(status = 1L)
