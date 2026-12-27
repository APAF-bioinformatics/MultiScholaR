# G2-29: the help of the three transcriptomics tests reaches the page, one at a time; a small study is told why the
# edgeR test is selected.

test_that("G2-29: each test's help is on the page, shown when that test is selected", {
    nodes <- omicDaTestChoiceNodes(list(test_choice = TRUE))
    html <- paste(as.character(htmltools::tagList(lapply(nodes, function(node) omicDaRenderNode(shiny::NS("de"), node)))),
        collapse = "")
    for (test in daTestMethods()) {
        expect_true(grepl(substr(daTestHelp()[[test]], 1L, 40L), html, fixed = TRUE), info = test)
        expect_true(grepl(sprintf("input.da_test == &#39;%s&#39;", test), html, fixed = TRUE), info = test)
    }
})

test_that("G2-29: with fewer than 20 samples per group the reason for the edgeR test is given", {
    testthat::local_mocked_bindings(trxDaRecommendation = function(...) list(test = daTestMethods()[[1L]], reason = "few",
        contrasts = data.frame(name = "B_vs_A", smaller = 3L, qualifies = FALSE)))
    data <- list(contrasts_tbl = data.frame(contrasts = "groupB-groupA", friendly_names = "B_vs_A"))
    notice <- as.character(trxDaTestNoticeTags(data, daTestMethods()[[1L]], "~ 0 + group"))
    expect_match(notice, "fewer than 20 samples in its smaller group. This test suits small studies.", fixed = TRUE)
    expect_null(trxDaTestNoticeTags(data, "wilcoxon", "~ 0 + group"))
})
