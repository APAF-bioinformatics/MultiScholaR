# VAL-1214 (APP-08): the Linux bundle's font configuration (packaging/linux/fonts/fonts.conf) resolves the generic
# family "sans" to Liberation Sans. The check against the built bundle is packaging/verify/check-fonts.R.

test_that("the bundle's fonts.conf resolves sans and Helvetica to Liberation Sans on Linux", {
    skip_if_not(identical(Sys.info()[["sysname"]], "Linux"), "Linux only")
    skip_if(!nzchar(Sys.which("fc-match")), "fc-match is not installed")
    conf <- testthat::test_path("..", "..", "packaging", "linux", "fonts", "fonts.conf")
    skip_if_not(file.exists(conf), "the packaging folder is not part of the installed package")
    host_fonts <- Sys.glob("/usr/share/fonts/truetype/liberation*")[1L]
    skip_if_not(!is.na(host_fonts) && length(list.files(host_fonts, "^LiberationSans-")) > 0L,
        "fonts-liberation is not installed on this host")

    folder <- withr::local_tempdir()
    file.copy(conf, file.path(folder, "fonts.conf"))
    dir.create(file.path(folder, "liberation"))
    file.copy(list.files(host_fonts, "[.]ttf$", full.names = TRUE), file.path(folder, "liberation"))
    withr::local_envvar(FONTCONFIG_FILE = file.path(folder, "fonts.conf"), XDG_CACHE_HOME = withr::local_tempdir())

    for (family in c("sans", "sans-serif", "Helvetica", "Arial")) {
        match <- system2("fc-match", c(shQuote(family), "-f", shQuote("%{family}\\n")), stdout = TRUE, stderr = TRUE)
        listing <- system2("fc-list", stdout = TRUE, stderr = TRUE)
        expect_identical(match, "Liberation Sans",
            info = paste(family, "in", host_fonts, "; config", Sys.getenv("FONTCONFIG_FILE"), "; fc-list:", paste(utils::head(listing, 3L), collapse = " | ")))
    }
})
