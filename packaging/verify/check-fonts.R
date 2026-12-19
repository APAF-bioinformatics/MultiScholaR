# VAL-1214 (APP-08): the bundled fonts in a bare container (network off, the bundle read-only under a path with
# spaces): the launcher points FONTCONFIG_FILE at the bundle's fonts.conf, the Liberation files and their licence are in
# the bundle, and a cairo_pdf drawn with the generic family "sans" embeds Liberation Sans, as does a ggplot2 figure
# saved with ggsave using device = cairo_pdf (not the app's grDevices::pdf path); systemfonts (the png path) and serif are checked too. Prints `VAL1214 <field> <value>` lines; exits 1 when a check fails.
arguments <- commandArgs(trailingOnly = TRUE)
bundle <- arguments[[1L]]
conf <- Sys.getenv("FONTCONFIG_FILE")
cat(sprintf("VAL1214 fontconfig_file %s\n", conf))
if (nzchar(conf) && file.exists(conf)) cat(paste0("VAL1214 conf| ", grep("<dir>|<cachedir>", readLines(conf, warn = FALSE), value = TRUE), "\n"), sep = "")
# fontconfig reads FC_DEBUG when it starts, at the first font use below: 1 match, 8 font sets, 16 cache
Sys.setenv(FC_DEBUG = "25")
files <- list.files(file.path(bundle, "fonts", "liberation"), pattern = "^Liberation(Sans|Serif|Mono)-.*[.]ttf$")
cat(sprintf("VAL1214 liberation_files %d\n", length(files)))
licence <- file.path(bundle, "fonts", "LICENSE-liberation-fonts.txt")
licence_ok <- file.exists(licence) && any(grepl("open font license", readLines(licence, warn = FALSE), ignore.case = TRUE))
cat(sprintf("VAL1214 licence_names_ofl %s\n", licence_ok))
embeddedFonts <- function(path) {
    bytes <- readBin(path, "raw", file.size(path))
    bytes[bytes == as.raw(0L)] <- as.raw(32L)
    text <- iconv(rawToChar(bytes), "latin1", "ASCII", sub = " ")
    found <- regmatches(text, gregexpr("(BaseFont|FontName) */[A-Za-z0-9+-]+", text))[[1L]]
    cat(sprintf("VAL1214 pdf_bytes %d font_mentions %d liberationsans_mentions %d\n", length(bytes), length(found),
        lengths(regmatches(text, gregexpr("LiberationSans", text)))))
    unique(sub("^(BaseFont|FontName) */", "", found))
}
pdf_path <- tempfile(fileext = ".pdf")
grDevices::cairo_pdf(pdf_path)
plot.new()
text(0.5, 0.5, "sans", family = "sans")
grDevices::dev.off()
direct <- embeddedFonts(pdf_path)
cat(sprintf("VAL1214 cairo_pdf_fonts %s\n", paste(direct, collapse = " ")))
ggsave_path <- tempfile(fileext = ".pdf")
ggplot2::ggsave(ggsave_path, ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point() +
    ggplot2::theme(text = ggplot2::element_text(family = "sans")), device = grDevices::cairo_pdf, width = 3, height = 3)
gg <- embeddedFonts(ggsave_path)
cat(sprintf("VAL1214 ggsave_fonts %s\n", paste(gg, collapse = " ")))
cat(sprintf("VAL1214 cache_files %s\n", paste(list.files(dirname(conf), recursive = TRUE), collapse = " ")))
# serif: a cairo_pdf drawn with family "serif" embeds Liberation Serif (aliases in fonts.conf.in)
serif_path <- tempfile(fileext = ".pdf")
grDevices::cairo_pdf(serif_path)
plot.new()
text(0.5, 0.5, "serif", family = "serif")
grDevices::dev.off()
serif <- embeddedFonts(serif_path)
cat(sprintf("VAL1214 cairo_pdf_serif_fonts %s\n", paste(serif, collapse = " ")))
# the png path (ragg, Shiny plots) asks systemfonts, which reads the same fontconfig
matched <- tryCatch(systemfonts::match_fonts("sans")$path, error = function(e) conditionMessage(e))
cat(sprintf("VAL1214 systemfonts_sans %s\n", paste(matched, collapse = " ")))
matched_serif <- tryCatch(systemfonts::match_fonts("serif")$path, error = function(e) conditionMessage(e))
cat(sprintf("VAL1214 systemfonts_serif %s\n", paste(matched_serif, collapse = " ")))
systemfonts_ok <- identical(unname(matched), file.path(bundle, "fonts", "liberation", "LiberationSans-Regular.ttf")) &&
    identical(unname(matched_serif), file.path(bundle, "fonts", "liberation", "LiberationSerif-Regular.ttf"))
ok <- systemfonts_ok && length(serif) > 0L && all(grepl("LiberationSerif", serif)) && nzchar(conf) && file.exists(conf) && grepl(file.path(bundle, "fonts", "liberation"), paste(readLines(conf, warn = FALSE), collapse = "\n"), fixed = TRUE) && length(files) >= 12L && licence_ok &&
    length(direct) > 0L && all(grepl("LiberationSans", direct)) && length(gg) > 0L && all(grepl("LiberationSans", gg))
if (!ok) quit(status = 1L)
