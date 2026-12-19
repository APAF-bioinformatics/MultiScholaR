# VAL-1214 (APP-08): the Linux bundle's font configuration (packaging/linux/fonts/fonts.conf.in, filled in as the launcher does) resolves the generic
# family "sans" to Liberation Sans. The check against the built bundle is packaging/verify/check-fonts.R.

test_that("the bundle's fonts.conf resolves R's font names to the Liberation faces on Linux", {
    skip_if_not(identical(Sys.info()[["sysname"]], "Linux"), "Linux only")
    skip_if(!nzchar(Sys.which("fc-match")), "fc-match is not installed")
    template <- testthat::test_path("..", "..", "packaging", "linux", "fonts", "fonts.conf.in")
    skip_if_not(file.exists(template), "the packaging folder is not part of the installed package")
    host_fonts <- Sys.glob("/usr/share/fonts/truetype/liberation*")[1L]
    skip_if_not(!is.na(host_fonts) && length(list.files(host_fonts, "^LiberationSans-")) > 0L,
        "fonts-liberation is not installed on this host")

    folder <- withr::local_tempdir()
    dir.create(file.path(folder, "liberation"))
    file.copy(list.files(host_fonts, "[.]ttf$", full.names = TRUE), file.path(folder, "liberation"))
    # the launcher's substitution (packaging/linux/Rscript): absolute font and cache folders in a copy of the template
    writeLines(sub("@CACHEDIR@", file.path(folder, "cache"), sub("@FONTDIR@", file.path(folder, "liberation"),
        readLines(template, warn = FALSE), fixed = TRUE), fixed = TRUE), file.path(folder, "fonts.conf"))
    withr::local_envvar(FONTCONFIG_FILE = file.path(folder, "fonts.conf"))

    expected <- c(sans = "Liberation Sans", "sans-serif" = "Liberation Sans", Helvetica = "Liberation Sans",
        Arial = "Liberation Sans", Symbol = "Liberation Sans", "no such family" = "Liberation Sans",
        serif = "Liberation Serif", times = "Liberation Serif", "Times New Roman" = "Liberation Serif",
        monospace = "Liberation Mono", mono = "Liberation Mono", courier = "Liberation Mono", "Courier New" = "Liberation Mono")
    for (family in names(expected)) {
        match <- system2("fc-match", c(shQuote(family), "-f", shQuote("%{family}\\n")), stdout = TRUE, stderr = TRUE)
        listing <- system2("fc-list", stdout = TRUE, stderr = TRUE)
        expect_identical(match, unname(expected[[family]]),
            info = paste(family, "in", host_fonts, "; config", Sys.getenv("FONTCONFIG_FILE"), "; fc-list:", paste(utils::head(listing, 3L), collapse = " | ")))
    }
})
