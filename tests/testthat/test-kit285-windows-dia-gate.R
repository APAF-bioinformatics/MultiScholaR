# KIT-285 (VAL-429): the native DIA route is qualified on Windows x86-64 as well as on Linux x86_64. These tests read the
# platform decisions of the R look-ups and of the manifest builder; the C branch and the lifecycle are falsified on a runner.

test_that("the native platform admits Linux x86_64 and Windows x86-64 with 80-bit long double, and nothing else", {
    linux <- c(sysname = "Linux", machine = "x86_64")
    expect_identical(diaNativePlatform(linux, 64L), "linux_amd64")
    expect_identical(diaNativePlatform(c(sysname = "Windows", machine = "x86-64"), 64L), "windows_amd64")
    expect_identical(diaNativePlatform(c(sysname = "Windows", machine = "x86_64"), 64L), "windows_amd64")
    expect_null(diaNativePlatform(linux, 53L))
    expect_null(diaNativePlatform(c(sysname = "Windows", machine = "x86-64"), 53L))
    expect_null(diaNativePlatform(c(sysname = "Windows", machine = "arm64"), 64L))
    expect_null(diaNativePlatform(c(sysname = "Linux", machine = "aarch64"), 64L))
    expect_null(diaNativePlatform(c(sysname = "Darwin", machine = "x86_64"), 64L))
})

test_that("the query module's folder follows R's architecture folder", {
    expect_identical(diaQueryLibsFolder(""), "libs")
    expect_identical(diaQueryLibsFolder("x64"), file.path("libs", "x64"))
})

test_that("the rollup gate refuses where the platform is unqualified, with its class, and asks the writer gate next where it is qualified", {
    local_mocked_bindings(diaNativePlatform = function(...) NULL)
    expect_error(diaRollupNativeInfo(), class = "dia_rollup_unavailable")
    local_mocked_bindings(diaNativePlatform = function(...) "windows_amd64",
        workflowFastWriterInfo = function(...) stop("writer reached"))
    expect_error(diaRollupNativeInfo(), "writer reached")
})

test_that("the direct writer's gate refuses an unqualified platform with its class", {
    skip_if_not_installed("fastduckdb")
    local_mocked_bindings(diaNativePlatform = function(...) NULL)
    expect_error(workflowFastWriterInfo(), class = "saved_entity_unsupported")
})

test_that("the manifest builder chooses the folder, support and the Windows route from the platform", {
    script <- file.path(testthat::test_path("..", "..", "src"), "build_dia_rsum.R")
    skip_if_not(file.exists(script), "the source script is not in this installed tree")
    expressions <- parse(script, keep.source = FALSE)
    definition <- Filter(function(e) is.call(e) && identical(e[[1L]], as.name("<-")) &&
        identical(e[[2L]], as.name("native_platform")), as.list(expressions))
    expect_length(definition, 1L)
    environment <- new.env()
    eval(definition[[1L]], environment)
    choose <- environment$native_platform
    expect_identical(choose(c(sysname = "Linux", machine = "x86_64"), 64L),
        list(folder = "linux_amd64", windows = FALSE, supported = TRUE))
    expect_identical(choose(c(sysname = "Windows", machine = "x86-64"), 64L),
        list(folder = "windows_amd64", windows = TRUE, supported = TRUE))
    expect_identical(choose(c(sysname = "Windows", machine = "x86_64"), 64L)$folder, "windows_amd64")
    expect_false(choose(c(sysname = "Windows", machine = "x86-64"), 53L)$supported)
    unsupported <- choose(c(sysname = "Darwin", machine = "arm64"), 64L)
    expect_identical(unsupported, list(folder = "linux_amd64", windows = FALSE, supported = FALSE))
    text <- readLines(script)
    expect_true(any(grepl("rdb|rdx|so|dll", text, fixed = TRUE)))
    expect_true(any(grepl("supported && !platform$windows", text, fixed = TRUE)))
})
