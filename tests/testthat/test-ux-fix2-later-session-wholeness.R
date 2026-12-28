library(testthat)

# A loaded session is the whole analysis: what it records is set, what it does not record is not left from the analysis
# that was open before. Made-up data only.

for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(sprintf("an .rds session leaves nothing of the earlier analysis behind (%s)", omic), {
    kind <- if (identical(omic, "lipidomics")) "lipid" else "metab"
    helper <- function(what) get(sprintf("module_ci_%s_da_%s", kind, what))
    counts <- paste0(if (kind == "lipid") "lipid" else "metabolite", "_counts")
    root <- withr::local_tempdir()
    session_data <- helper("session_data")()
    session_data$config_list <- list(da = list(mode = "saved"))
    session_data[[counts]] <- list(saved = 1L)
    saveRDS(session_data, file.path(root, paste0(kind, "_filtered_session_data_latest.rds")))

    workflow <- helper("workflow")(session_data$current_s4_object)
    workflow$config_list <- list(da = list(mode = "earlier"))
    workflow$qc_params <- list(earlier = TRUE)
    workflow[[counts]] <- list(earlier = 99L)
    workflow$organism_name <- "Earlier organism"
    workflow$taxon_id <- 1
    result <- helper("load")(list(source_dir = root), workflow, helper("data_env")(), helper("capture_ui")())

    expect_identical(result$status, "success")
    expect_identical(shiny::isolate(workflow$config_list$da$mode), "saved")
    expect_identical(shiny::isolate(workflow[[counts]]), list(saved = 1L))
    for (field in c("qc_params", "organism_name", "taxon_id")) expect_null(shiny::isolate(workflow[[field]]), info = field)
  })
})

test_that("a proteomics session without a recorded organism does not keep the earlier one", {
  workflow <- new.env(parent = emptyenv())
  workflow$organism_name <- "Earlier organism"
  workflow$taxon_id <- 1
  restoreDIANativeOrganism(workflow, list(.context = list(snapshot = list())))
  expect_null(workflow$organism_name)
  expect_null(workflow$taxon_id)
  restoreDIANativeOrganism(workflow, list(.context = list(snapshot = list(organism = list(taxon_id = 10090,
    organism_name = "Mus musculus")))))
  expect_identical(workflow$organism_name, "Mus musculus")
  expect_identical(workflow$taxon_id, 10090)
})
