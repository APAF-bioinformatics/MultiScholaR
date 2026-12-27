library(testthat)

# Lipidomics, metabolomics and RNA refuse the analysis of a design without comparisons; a session holding none still
# opens. Made-up data only.
local({
    for (file in c("test-workflow-omics-sessions.R", "test-ux-fix2-omics-session.R", "test-ux-fix2-session-h2.R",
            "test-ux-fix2-session-rds.R")) {
        for (e in parse(testthat::test_path(file))) {
            if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, parent.frame(2L))
        }
    }
})

for (omic in c("lipidomics", "metabolomics")) local({
    case <- omicsSessionCase(omic)
    test_that(sprintf("a %s session without comparisons opens", case$omic), {
        skip_if_not(workflowOwnerCapable())
        for (none in list(NULL, data.frame())) {
            root <- withr::local_tempdir()
            paths <- h2Project(case, file.path(root, "a"))
            file <- rdsFile(case, root, edit = function(value) {
                value["contrasts_tbl"] <- list(none)
                value
            })
            loaded <- h2Load(case, paths, file)
            expect_identical(loaded$result$status, "success", info = loaded$notes)
            expect_false(file.exists(file.path(paths$source_dir, "contrast_strings.tab")))
        }
    })
})

test_that("a transcriptomics session without comparisons opens", {
    helpers <- new.env(parent = globalenv())
    for (e in parse(testthat::test_path("test-ux-fix-trx-session.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    helpers$trxSessionSkip()
    root <- withr::local_tempdir()
    corpus <- file.path(root, "corpus")
    dir.create(corpus)
    design <- helpers$trxSessionCorpus(corpus) # written first: the next call reads the files before it uses the design
    exported <- helpers$trxSessionNormalised(file.path(root, "made"), corpus, design, FALSE)
    exported$workflow$contrasts_tbl <- NULL
    unlink(file.path(exported$paths$source_dir, "contrast_strings.tab"))
    helpers$trxSessionExport(exported)
    archive <- list.files(exported$paths$source_dir, "[.]msdia[.]tar$", full.names = TRUE)[[1L]]
    empty <- helpers$trxSessionEmptyProject(file.path(root, "empty"))
    loaded <- shiny::isolate(loadTrxDaSession(empty$session, empty$workflow, new.env(), empty$paths, chosen = archive))
    expect_identical(loaded$status, "success", info = loaded$message)
    expect_null(shiny::isolate(empty$workflow$contrasts_tbl))
})
