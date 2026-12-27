# A design in use whose runs would be joined only because their replicate number is missing: the differential analysis
# says so before Run and refuses the press. Sessions still load.

missingDaDesign <- function(replicates) {
  design <- data.frame(Run = paste0("s", 1:8), group = rep(c("KO", "WT"), each = 4), replicates = replicates,
    stringsAsFactors = FALSE)
  design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
  design
}

missingDaRefusal <- function(design, id = "tech_rep_group", summed = NULL) {
  MultiScholaR:::omicsMissingNumberRefusal(list(design_matrix = design,
    slots = list(sample_id = "Run", group_id = "group", technical_replicate_id = id,
      args = list(technical_replicates_summed = summed))))
}

test_that("the refusal names the runs the analysis would join, and only then", {
  emptied <- missingDaDesign(c(NA, NA, NA, NA, 1:4))
  expect_identical(missingDaRefusal(emptied), paste("Runs s1, s2, s3, s4 have no replicate number, so the runs of a group",
    "would be analysed as one sample: give each its replicate number on the Design page, save the design, and run Quality Control, Normalisation and the later steps again."))
  expect_null(missingDaRefusal(missingDaDesign(1:8)))
  expect_match(missingDaRefusal(missingDaDesign(rep(NA, 8))), "Runs s1, s2, s3, s4, s5, s6, s7, s8 have no", fixed = TRUE)
  # also where no technical-replicate column is declared: the differential analysis would test each run by itself, but
  # the integration input still averages the runs of one `tech_rep_group`, so the refusal stays
  expect_identical(MultiScholaR:::integrationInputBiologicalSampleColumn(emptied, NA_character_, "Run"), "tech_rep_group")
  expect_match(missingDaRefusal(emptied, id = NA_character_), "Runs s1, s2, s3, s4 have no replicate number")
})

test_that("counts already added together for want of a number are named, with the import as the way out", {
  # a transcriptomics design after the sum: one row per unit, the first run's row
  design <- data.frame(Run = c("KO_NA", "WT_1", "WT_2"), group = c("KO", "WT", "WT"), replicates = c(NA, 1, 2),
    tech_rep_group = c("KO_NA", "WT_1", "WT_2"), stringsAsFactors = FALSE)
  summed <- list(KO_NA = c("s1", "s2"), WT_1 = c("s3", "s4"), WT_2 = c("s5", "s6"))
  expect_identical(missingDaRefusal(design, summed = summed), paste("The counts of runs s1, s2 were added together as one",
    "sample because they have no replicate number: import your data again, and give each run its replicate number on the",
    "Design page or in the design file."))
  design$tech_reps <- c(1, NA, NA)
  expect_null(missingDaRefusal(design, summed = summed))
})

for (omic in c("lipid", "metab")) local({
  omic <- omic
  test_that(sprintf("a loaded %s session with emptied numbers is ready for nothing and says why", omic), {
    fixture <- omicsDaCoreLikeFixture(omic, list(formula_string = "~ 0 + group"))
    path <- file.path(fixture$paths$source_dir, fixture$session_load$file)
    data <- readRDS(path)
    object <- data$current_s4_object
    design <- object@design_matrix
    design$replicates <- NA
    design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    object@design_matrix <- design
    object@technical_replicate_id <- "tech_rep_group"
    data$current_s4_object <- object
    saveRDS(data, path)
    owner <- omicsOwnerSession()
    out <- suppressMessages(shiny::withReactiveDomain(owner, loadWorkflowOmicsDaSession(fixture$binding,
      fixture$bus, new.env(parent = emptyenv()), fixture$paths, fixture$session_load, replace = TRUE)))
    expect_identical(out$status, "success")
    manager <- fixture$bus$state_manager
    refusal <- MultiScholaR:::workflowMissingNumberRefusal(manager)
    # every number in every group is missing; the file holds only the normalised table, so the way out is a new import
    expect_match(refusal,
      sprintf("Runs %s have no replicate number", paste(design$Run, collapse = ", ")), fixed = TRUE)
    expect_match(refusal, "import your data again on the Setup & Import tab", fixed = TRUE)
    expect_false(grepl("pooled or QC", refusal))
    config <- omicGuiConfig(if (omic == "lipid") "lipidomics" else "metabolomics")
    check <- suppressMessages(shiny::withReactiveDomain(owner, MultiScholaR:::omicDaRunCheck(fixture$bus, config$da,
      config$binding$binding, list(reference = manager$current_state), fixture$bus$contrasts_tbl,
      list(formula_string = "~ 0 + group"))))
    expect_identical(check$refusal, refusal)
  })
})
