# Independent audit (throwaway branch): the control list a load put on the bus after a design-folder import whose commit fails late.
library(testthat)
for (e in parse(testthat::test_path("test-ux-fix2-design-folder.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e)
for (omic in c("lipidomics", "metabolomics", "transcriptomics")) local({
  omic <- omic
  test_that(paste("lists after a late failure", omic), {
    skip_if_not(workflowOwnerCapable())
    project <- .uxds_project(omic); bus <- project$workflow
    folder <- withr::local_tempdir(); file.copy(list.files(project$folder, full.names = TRUE), folder, recursive = TRUE)
    writeOmicsDesignControlList(folder, list(ruv_control_list = c("own1", "own2")))
    seen <- character()
    testthat::local_mocked_bindings(removeModal = function(...) invisible(NULL), removeNotification = function(...) invisible(NULL),
      showNotification = function(ui, ...) seen <<- c(seen, paste(as.character(ui), collapse = " ")), .package = "shiny")
    bus$ruv_control_list <- c("g1", "g2"); bus$session_control_list <- c("g1", "g2"); bus$session_da_test <- "limma_voom"; bus$new_data_at <- NULL
    held <- function() shiny::isolate(list(bus$ruv_control_list, bus$session_control_list, bus$session_da_test, bus$new_data_at))
    good <- project$config; project$config$design$record_provenance <- function(...) stop("the record could not be written")
    design_before <- shiny::isolate(bus$design_matrix); config_before <- shiny::isolate(bus$config_list)
    .uxds_import(project, folder)
    cat("\nAUD | LISTS |", omic, "| failed:", jsonlite::toJSON(held(), null = "null"), "| said:", paste(seen, collapse = " / "), "\n")
    cat("AUD | BUS |", omic, "| design as before:", identical(shiny::isolate(bus$design_matrix), design_before), "| config as before:", identical(shiny::isolate(bus$config_list), config_before), "\n")
    expect_match(paste(seen, collapse = " "), "the record could not be written")
    expect_identical(held(), list(c("g1", "g2"), c("g1", "g2"), "limma_voom", NULL))
    bus$ruv_control_list <- c("typed"); .uxds_import(project, folder)   # a list typed by hand between the attempts
    cat("AUD | LISTS |", omic, "| failed again after a typed list:", jsonlite::toJSON(held(), null = "null"), "\n")
    expect_identical(shiny::isolate(bus$ruv_control_list), "typed")
    bus$ruv_control_list <- c("g1", "g2"); project$config <- good; .uxds_import(project, folder)
    cat("AUD | LISTS |", omic, "| completed:", jsonlite::toJSON(held(), null = "null", auto_unbox = TRUE), "\n")
    expect_identical(shiny::isolate(bus$ruv_control_list), c("own1", "own2"))
    expect_null(shiny::isolate(bus$session_control_list)); expect_false(is.null(shiny::isolate(bus$new_data_at)))
  })
})
