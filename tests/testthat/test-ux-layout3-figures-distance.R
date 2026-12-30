# D31 (approved 2026-12-29): "Binary" is not offered as a heat map distance (it reads values as present or absent).

test_that("the heat map's distance list has Canberra and no Binary", {
    code <- paste(deparse(omicDaPluginHeatmapTab), collapse = "")
    expect_match(code, "canberra", fixed = TRUE)
    expect_false(grepl("binary", code, ignore.case = TRUE))
})
