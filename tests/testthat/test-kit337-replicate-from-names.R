# KIT-337: the design builder numbered replicates by their position in the selection (start, start + 1, ...). A group
# with replicates 1, 2, 3, 5, 6 (4 missing) was numbered 1 to 5. The builder can now take the numbers from the sample
# names when asked; unticked, the numbering is exactly what it was.
library(testthat)

kit337Design <- function(runs) {
  tibble::tibble(Run = runs, group = NA_character_, factor1 = NA_character_, factor2 = NA_character_,
    factor3 = NA_character_, batch = NA_character_, replicates = NA_integer_, tech_reps = NA_integer_)
}

kit337Runs <- c("Sera_1", "Sera_2", "Sera_3", "Sera_5", "Sera_6")

test_that("names with a gap keep their own numbers when asked, in design order whatever the selection order", {
  design <- kit337Design(kit337Runs)
  named <- applyOmicsDesignMetadataAssignment(design, rev(kit337Runs), "Sera", "", "", 1L, replicateFromNames = TRUE)
  expect_identical(as.integer(named$replicates), c(1L, 2L, 3L, 5L, 6L))
  named_prot <- applyProtDesignMetadataAssignment(design, kit337Runs, "Sera", "", "", 1L, replicateFromNames = TRUE)
  expect_identical(as.integer(named_prot$replicates), c(1L, 2L, 3L, 5L, 6L))
})

test_that("unticked, the numbering is unchanged: consecutive from the start, as the shared and the proteomics edits always gave", {
  design <- kit337Design(kit337Runs)
  positional <- applyOmicsDesignMetadataAssignment(design, kit337Runs, "Sera", "", "", 1L)
  expect_identical(positional$replicates, seq(1L, length.out = 5L))
  expect_identical(applyOmicsDesignMetadataAssignment(design, kit337Runs, "Sera", "", "", 1L, replicateFromNames = FALSE),
    positional)
  prot <- applyProtDesignMetadataAssignment(design, kit337Runs, "Sera", "", "", 1L)
  expect_identical(prot$replicates, 1:5)
  # A design already numbered 1..n in order gives the same table either way.
  inorder <- kit337Design(paste0("WT_", 1:4))
  expect_identical(applyOmicsDesignMetadataAssignment(inorder, inorder$Run, "WT", "", "", 1L, replicateFromNames = TRUE)$replicates,
    as.integer(applyOmicsDesignMetadataAssignment(inorder, inorder$Run, "WT", "", "", 1L)$replicates))
})

test_that("names that carry no usable number are refused, never guessed", {
  design <- kit337Design(c("A_x", "A_y", "B_1", "C_1", "50480", "D_1", "D_1x"))
  for (runs in list(c("A_x", "A_y"), c("B_1", "C_1"), "50480", c("D_1", "D_1x"))) {
    expect_error(applyOmicsDesignMetadataAssignment(design, runs, "G", "", "", 1L, replicateFromNames = TRUE),
      class = "omics_design_replicate_names_refused")
    expect_error(applyProtDesignMetadataAssignment(design, runs, "G", "", "", 1L, replicateFromNames = TRUE),
      class = "omics_design_replicate_names_refused")
  }
  expect_null(omicsDesignReplicateNumbersFromNames(c("Sera_5", "Sera_5")))
  expect_null(omicsDesignReplicateNumbersFromNames(c("Sera_0", "Sera_1")))
  expect_identical(omicsDesignReplicateNumbersFromNames(c("Sera_5", "Sera_6")), c(5L, 6L))
})

test_that("the builder offers the box, off by default, in the shared control and the proteomics UI", {
  expect_match(as.character(mod_prot_design_builder_ui("b")), "replicate_from_names")
  shared <- htmltools::renderTags(omicsDesignReplicateNameControl(function(id) id))$html
  expect_match(shared, "replicate_from_names")
  expect_false(grepl("checked", shared))
})

test_that("VAL-826: a gap in the trailing numbers warns, and the numbers stay positional", {
  gapped <- omicsDesignReplicateGapWarning(kit337Runs, 1:5)
  expect_match(gapped, "skip a number")
  expect_match(gapped, "no 4")
  expect_match(gapped, "numbered 1, 2, 3, 4, 5")
  expect_match(gapped, "two steps")
  expect_match(gapped, "import a design")
  ids <- paste0("5047", 6:8)
  expect_match(omicsDesignReplicateGapWarning(c(ids, "50480", "50481"), 1:5), "no 50479")
  # Any order of selection is read by number.
  expect_match(omicsDesignReplicateGapWarning(rev(kit337Runs), 5:1), "numbered 1, 2, 3, 4, 5")
  # The assignment itself is unchanged by the gap.
  design <- kit337Design(kit337Runs)
  expect_identical(applyOmicsDesignMetadataAssignment(design, kit337Runs, "Sera", "", "", 1L)$replicates, 1:5)
})

test_that("VAL-826: no warning for consecutive numbers, names without numbers, mixed text or repeats", {
  expect_null(omicsDesignReplicateGapWarning(paste0("Sera_", 1:5), 1:5))
  expect_null(omicsDesignReplicateGapWarning(paste0("S", 7:12), 1:6))
  expect_null(omicsDesignReplicateGapWarning(paste0("5047", 6:9), 1:4))
  expect_null(omicsDesignReplicateGapWarning(c("WT_a", "WT_b"), 1:2))
  expect_null(omicsDesignReplicateGapWarning(c("Sera_1", "Sera_x"), 1:2))
  expect_null(omicsDesignReplicateGapWarning(c("Sera_1", "RPMI_3"), 1:2))
  expect_null(omicsDesignReplicateGapWarning(c("Sera_1", "Sera_1"), 1:2))
  expect_null(omicsDesignReplicateGapWarning("Sera_3", 1L))
})
