# KIT-440 (VAL-1014): the Linux bundle's R uses the distribution's reference BLAS and LAPACK (libblas3, liblapack3), as the
# oracle runner and R for Windows do, instead of the OpenBLAS that the sysreqs list happened to install. Text checks of the
# build scripts, the workflow and the two verification scripts (the build runs on a runner, not here): the sysreqs phase only
# puts the reference libraries on disk, the phase `blas` selects them after the library step, assemble.sh refuses a bundle
# that holds OpenBLAS, and the host check and the lanes step print and check the libraries in use. packaging/ and .github/ are
# not in the built package (.Rbuildignore), hence the skips. On the base commit none of these lines exists: every block fails.

pathOf <- function(...) testthat::test_path("..", "..", ...)

linesOf <- function(path) {
    testthat::skip_if_not(file.exists(path), "packaging/ and .github/ are not part of the built package")
    readLines(path, warn = FALSE)
}

# The lines of one phase of build.sh: from `<phase>)` to the closing `    ;;` of that case branch (nested cases are indented deeper).
phaseOf <- function(lines, phase) {
    start <- which(lines == paste0(phase, ")"))
    if (length(start) != 1L) return(character())
    stop_at <- which(lines == "    ;;" & seq_along(lines) > start)
    if (!length(stop_at)) return(character())
    lines[start:stop_at[[1L]]]
}

has <- function(lines, text) any(grepl(text, lines, fixed = TRUE))

test_that("KIT-440: the sysreqs phase puts libblas3 and liblapack3 on disk after the list and selects nothing", {
    build <- linesOf(pathOf("packaging", "linux", "build.sh"))
    sysreqs <- phaseOf(build, "sysreqs")
    expect_true(length(sysreqs) > 0L)
    list_install <- grep('apt-get install -y --no-install-recommends $(sort -u', sysreqs, fixed = TRUE)
    reference_install <- grep("apt-get install -y --no-install-recommends libblas3 liblapack3", sysreqs, fixed = TRUE)
    expect_length(list_install, 1L)
    expect_length(reference_install, 1L)
    expect_true(length(list_install) == 1L && length(reference_install) == 1L && reference_install > list_install)
    # selecting is the job of the phase `blas`, after the library is installed (the oracle environment's order)
    expect_false(has(sysreqs, "update-alternatives"))
})

test_that("KIT-440: the phase blas selects the reference libraries for both alternatives and fails when R still reports OpenBLAS", {
    build <- linesOf(pathOf("packaging", "linux", "build.sh"))
    blas <- phaseOf(build, "blas")
    expect_true(length(blas) > 0L)
    expect_true(has(blas, "update-alternatives --set libblas.so.3-x86_64-linux-gnu /usr/lib/x86_64-linux-gnu/blas/libblas.so.3"))
    expect_true(has(blas, "update-alternatives --set liblapack.so.3-x86_64-linux-gnu /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3"))
    # the build-prefix R, not whatever Rscript is on the path
    check <- grep("extSoftVersion", blas, value = TRUE)
    expect_length(check, 1L)
    expect_true(length(check) == 1L && startsWith(trimws(check), '"$rscript"'))
    expect_true(length(check) == 1L && grepl("La_library()", check, fixed = TRUE) && grepl("openblas", check, fixed = TRUE) && grepl("quit(status = 1L)", check, fixed = TRUE))
    expect_true(has(blas, "dpkg-query -W"))
})

test_that("KIT-440: the workflow runs the blas step after the library step and before assemble, with no condition that could skip it", {
    workflow <- linesOf(pathOf(".github", "workflows", "distributable.yml"))
    library_at <- grep("build.sh library$", workflow)
    blas_at <- grep("build.sh blas$", workflow)
    assemble_at <- grep("build.sh assemble$", workflow)
    expect_length(blas_at, 1L)
    expect_true(length(library_at) == 1L && length(blas_at) == 1L && length(assemble_at) == 1L && library_at < blas_at && blas_at < assemble_at)
    if (length(blas_at) == 1L) {
        # the step's own lines: from its name to its run line carry no `if:`
        name_at <- max(grep("^      - name: ", workflow)[grep("^      - name: ", workflow) < blas_at])
        expect_false(any(grepl("^        if:", workflow[name_at:blas_at])))
    }
})

test_that("KIT-440: assemble.sh stops on OpenBLAS and names the owning packages and the sha256 of the two reference libraries", {
    assemble <- linesOf(pathOf("packaging", "linux", "assemble.sh"))
    resolved <- grep("grep -q 'libopenblas' \"$ldd_out\"", assemble, fixed = TRUE)
    copy <- grep('cp -L "$lib" "$bundle/syslib/"', assemble, fixed = TRUE)
    expect_length(resolved, 1L)
    expect_length(copy, 1L)
    # an OpenBLAS the objects resolve is refused before anything is copied
    expect_true(length(resolved) == 1L && length(copy) == 1L && resolved < copy)
    expect_true(has(assemble, '[ "$(owner_of libblas.so.3)" = libblas3 ]'))
    expect_true(has(assemble, '[ "$(owner_of liblapack.so.3)" = liblapack3 ]'))
    expect_true(has(assemble, "find \"$bundle/syslib\" -name 'libopenblas*'"))
    expect_true(has(assemble, 'patchelf --print-needed "$bundle/syslib/$lib"'))
    expect_true(has(assemble, "sha256sum"))
})

test_that("KIT-440: the host check and the lanes step judge the libraries by La_library() and by mapped OpenBLAS objects, not by the BLAS path", {
    host <- linesOf(pathOf("packaging", "verify", "host-check.R"))
    expect_true(has(host, 'check("La_library() is the bundle\'s liblapack.so.3"'))
    expect_true(has(host, 'check("no OpenBLAS object is mapped in this R or its child R"'))
    # the "before" phase puts the host's libraries first and is not asked
    expect_true(has(host, 'if (!grepl("(before)", label, fixed = TRUE))'))
    lanes <- linesOf(pathOf("packaging", "verify", "run-lanes.R"))
    expect_true(has(lanes, "FPRINT LANES HOST platform=%s; cpu=%s; BLAS=%s; LAPACK=%s; openblas_mapped=%s"))
})
