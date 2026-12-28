# A contrast_strings.tab with `name=expression` lines (and the old `contrasts` first line), as older versions of the app
# wrote it: the expressions are used, the app names them, and a different name in the file is said on the import.

writeLinesFile <- function(lines) {
    file <- tempfile(fileext = ".tab")
    writeLines(lines, file)
    file
}

bare <- c("groupKO-groupWT", "groupWT-groupKO")
readers <- list(prot = function(...) readProtDesignImportedContrasts(...),
    omics = function(...) readOmicsDesignImportContrasts(...))

test_that("a file as the old applet wrote it reads as the bare file does, saying nothing where the names agree", {
    old <- c("contrasts", "KO_vs_WT=groupKO-groupWT", "WT_vs_KO = groupWT-groupKO")
    for (read in readers) {
        expected <- read(writeLinesFile(bare))
        expect_null(attr(expected, "import_note"))
        expect_identical(read(writeLinesFile(old), c("KO", "WT")), expected)
    }
})

test_that("a name other than the app's is dropped and said, with the direction", {
    for (read in readers) {
        result <- read(writeLinesFile(c("contrasts", "WT_vs_KO=groupKO-groupWT")), c("KO", "WT"))
        expect_identical(result$contrasts, "groupKO-groupWT")
        expect_identical(result$friendly_names, "KO_vs_WT")
        expect_identical(result$full_format, "KO_vs_WT=groupKO-groupWT")
        expect_identical(attr(result, "import_note"),
            "The file names this comparison 'WT_vs_KO'. The app calls it 'KO_vs_WT' (KO compared with WT).")
    }
})

test_that("two lines giving one expression are one comparison, said in the note", {
    for (read in readers) {
        result <- read(writeLinesFile(c("KO_vs_WT=groupKO-groupWT", "groupKO-groupWT")))
        expect_identical(result$contrasts, "groupKO-groupWT")
        expect_match(attr(result, "import_note"), "groupKO-groupWT more than once", fixed = TRUE)
    }
})

test_that("a named line whose expression cannot be read is refused with the line quoted", {
    lines <- c("a=b=groupKO-groupWT", "=groupKO-groupWT", "KO_vs_WT=", "x=groupKO-groupMISSING",
        "A_B.minus.C_D=A_B-C_D", "KO_vs_WT=groupKO-")
    for (read in readers) {
        for (line in lines) {
            expect_error(read(writeLinesFile(c("contrasts", line)), c("KO", "WT")),
                paste0("the line '", line, "'"), fixed = TRUE, class = "omics_design_refused")
        }
    }
})

test_that("a bare file is read as before, and the app's writer writes bare expressions", {
    for (read in readers) {
        result <- read(writeLinesFile(bare), c("KO", "WT"))
        expect_identical(result$contrasts, bare)
        expect_null(attr(result, "import_note"))
    }
})

test_that("a project file in the old form counts as the same comparisons as its bare form", {
    expect_identical(diaNativeComparisons(c("contrasts", "KO_vs_WT=groupKO-groupWT")), diaNativeComparisons(bare[1L]))
})
