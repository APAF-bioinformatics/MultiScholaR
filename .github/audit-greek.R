a <- commandArgs(TRUE); root <- a[[1]]; out <- a[[3]]; pop <- a[[4]]
.libPaths(c(.libPaths(), a[[2]])); Sys.setenv(NOT_CRAN = "true", PATH = paste(pop, Sys.getenv("PATH"), sep = ";"))
ns <- asNamespace("MultiScholaR")
cat("R", as.character(getRversion()), "locale", Sys.getlocale("LC_CTYPE"), "cairo capability", capabilities("cairo"), "works", ns$figureCairoWorks(), "\n"); print(grDevices::grSoftVersion()); cat("pdftotext:", Sys.which("pdftotext"), "\n")
say <- function(f) { x <- system2(file.path(pop, "pdftotext.exe"), c("-enc", "UTF-8", shQuote(f), "-"), stdout = TRUE); Encoding(x) <- "UTF-8"
  cat("PDF", basename(f), "alpha", any(grepl("\u03b1", x)), "beta", any(grepl("\u03b2", x)), "e-acute", any(grepl("\u00e9|e\u0301", x)), "bytes", file.size(f), "\n"); print(system2(file.path(pop, "pdffonts.exe"), shQuote(f), stdout = TRUE))
  system2(file.path(pop, "pdftoppm.exe"), c("-png", "-r", "80", "-f", "1", "-l", "1", shQuote(f), shQuote(sub("[.]pdf$", "", f)))) }
name <- "\u03b1-tocopherol \u03b2 caf\u00e9"
p <- ggplot2::ggplot(data.frame(x = 1:2, y = 1:2, n = c(name, "plain")), ggplot2::aes(x, y, label = n)) + ggplot2::geom_text() + ggplot2::ggtitle(name)
warned <- function(code) withCallingHandlers(code, warning = function(w) { cat("WARNING", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
f <- file.path(out, "helper.pdf"); warned(ns$saveFigureFile(f, p, width = 5, height = 4)); say(f)
f <- file.path(out, "fallback.pdf"); warned(ns$saveFigureFile(f, p, width = 5, height = 4, cairo = FALSE)); say(f)
f <- file.path(out, "device.pdf"); warned({ ns$openFigurePdf(f, 6, 5); plot(1, main = name); plot(2, main = name); grDevices::dev.off() }); say(f); print(system2(file.path(pop, "pdfinfo.exe"), shQuote(f), stdout = TRUE))
dir.create(file.path(out, "m\u00e9tabol \u03b1"), showWarnings = FALSE); f <- file.path(out, "m\u00e9tabol \u03b1", "helper.pdf"); r <- try(warned(ns$saveFigureFile(f, p, width = 5, height = 4))); cat("folder with accents and Greek:", file.exists(f), file.size(f), "\n")
f <- file.path(out, "device2.pdf"); r <- try(warned({ ns$openFigurePdf(sub("device2", "m\u00e9tabol \u03b1/device2", f), 6, 5); plot(1, main = name); grDevices::dev.off() })); cat("device in that folder:", file.exists(sub("device2", "m\u00e9tabol \u03b1/device2", f)), "\n")
setwd(root); env <- new.env(parent = ns)
r <- as.data.frame(testthat::test_file("tests/testthat/test-ux-fix2-da-pdf-greek.R", env = env, load_helpers = FALSE, reporter = "summary", stop_on_failure = FALSE))
print(r[, c("test", "nb", "passed", "failed", "skipped", "error")], row.names = FALSE)
unlink(file.path(out, "m\u00e9tabol \u03b1"), recursive = TRUE)
