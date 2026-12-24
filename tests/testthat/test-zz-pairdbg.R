test_that("debug: the small project's inputs after the rewrite", {
    src <- parse(testthat::test_path("test-integration-gui.R"))
    env <- environment()
    for (e in src) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
    project <- intGuiSmallProject(c("A_1", "A_1", "A_2", "A_2", "B_1", "A_3", "B_2", "B_2"))
    show <- function(tag) {
        for (omic in c("proteomics", "lipidomics")) {
            input <- readIntegrationInputWithMatrices(file.path(project$paths$integration_dir, omic))
            message("PAIRDBG ", tag, " ", omic)
            for (v in input$views) {
                message(paste(utils::capture.output({ str(v$matrix); print(v$matrix); print(v$features); print(input$samples) }), collapse = "\n"))
            }
        }
    }
    preview <- function(tag) {
        bus <- intGuiImported(project$paths)
        r <- tryCatch({
            integrationAlignmentPreview(integrationImportedObject(shiny::isolate(bus$state_manager), INTEGRATION_PREVIEW_FIELDS),
                shiny::isolate(bus$integration_import$views))
            "ok"
        }, error = function(e) conditionMessage(e))
        message("PAIRDBG preview ", tag, ": ", r)
    }
    show("before")
    preview("before")
    rewrite <- function(omic, change) {
        dir <- file.path(project$paths$integration_dir, omic)
        input <- readIntegrationInputWithMatrices(dir)
        out <- change(list(manifest = input$manifest, samples = input$samples,
            matrices = lapply(input$views, function(view) view$matrix),
            features = lapply(input$views, function(view) view$features)))
        unlink(dir, recursive = TRUE)
        writeIntegrationInput(dir, out$manifest, out$samples, out$matrices, out$features)
    }
    rewrite("proteomics", function(x) x)
    preview("proteomics rewritten unchanged")
    rewrite("lipidomics", function(x) x)
    show("after")
    preview("both rewritten unchanged")
    expect_true(TRUE)
})
