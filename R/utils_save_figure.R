#' Whether Cairo graphics work here. `capabilities("cairo")` only says that R was built with Cairo: where the library
#' cannot be loaded, `grDevices::cairo_pdf()` only warns and writes no file.
#' @noRd
figureCairoWorks <- function() {
    isTRUE(unname(capabilities("cairo"))) && nzchar(suppressWarnings(grDevices::grSoftVersion()[["cairo"]]))
}

#' Save a figure so that a PDF keeps Greek and accented letters
#'
#' `ggplot2::ggsave()`'s own PDF device writes a letter outside its encoding (Greek, an accent stored as a separate
#' character) as dots, with only a warning. A path ending in `.pdf` is written with `grDevices::cairo_pdf` where R has
#' Cairo graphics; without them, and for every other format, ggsave's own device is used.
#' @param path The file.
#' @param plot The plot.
#' @param ... Passed to `ggplot2::ggsave()` (`width`, `height`, `units`, `dpi`, `bg`).
#' @param cairo Whether Cairo graphics work here; an argument so that the fall-back can be tested.
#' @return `path`, invisibly.
#' @noRd
saveFigureFile <- function(path, plot, ..., cairo = figureCairoWorks()) {
    if (grepl("\\.pdf$", path, ignore.case = TRUE) && isTRUE(unname(cairo))) {
        ggplot2::ggsave(path, plot, ..., device = grDevices::cairo_pdf)
    } else {
        ggplot2::ggsave(path, plot, ...)
    }
    invisible(path)
}

#' Open a PDF device for figures drawn on it (heat maps, several pages, base graphics) that keeps Greek and accented
#' letters. The caller closes it with `grDevices::dev.off()`.
#' @param path The file.
#' @param width,height The page, in inches.
#' @param onefile Whether later pages go into the same file, as in `grDevices::cairo_pdf()`.
#' @param cairo As for `saveFigureFile()`.
#' @return `path`, invisibly.
#' @noRd
openFigurePdf <- function(path, width = 7, height = 7, onefile = TRUE, cairo = figureCairoWorks()) {
    if (isTRUE(unname(cairo))) {
        grDevices::cairo_pdf(path, width = width, height = height, onefile = onefile)
    } else {
        grDevices::pdf(path, width = width, height = height, onefile = onefile)
    }
    invisible(path)
}

#' The sentence for a page that has just saved figures with `saveFigureFile()`: NULL unless a PDF was among them and R
#' has no Cairo graphics.
#' @param files The files saved.
#' @param cairo As for `saveFigureFile()`.
#' @noRd
saveFigurePdfNote <- function(files, cairo = figureCairoWorks()) {
    if (isTRUE(unname(cairo)) || !any(grepl("\\.pdf$", files, ignore.case = TRUE))) return(NULL)
    paste("This installation of R has no Cairo graphics, so Greek and some other letters may be missing or shown as",
        "dots in the PDF figures. Check the names in them.")
}
