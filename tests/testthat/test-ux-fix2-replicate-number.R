# A replicate number that is empty, not whole or below 1 is refused with one sentence and changes nothing: the number
# typed for technical replicates, and the starting number of Assign.

uxnLanes <- c("prot_lfq", "prot_dia", "lipid_canonical", "metab_lc", "trx_screen")

uxnBad <- list(empty = NA_integer_, zero = 0L, negative = -1L, fraction = 1.5)

uxnLane <- function(lane_id, actions) {
  kit247Lane(lane_id, "import", function(api, probe) {
    tab <- if (identical(probe$lane$omic_type, "proteomics")) "design_matrix-" else "design-"
    b <- function(name) paste0(tab, "builder-", name)
    a <- list(
      set = function(...) {
        v <- list(...)
        names(v) <- b(names(v))
        api$set(v)
      },
      click = function(name) {
        probe$clear_notes()
        kit247Click(api, b(name))
        probe$flush()
        probe$notes()
      },
      save = function() {
        probe$clear_notes()
        kit247Click(api, b("save_results"))
        probe$flush()
        design <- as.data.frame(probe$bus("design_matrix"))
        list(design = design, notes = probe$notes())
      })
    api$set(stats::setNames(list("design"), api$tabs))
    design <- guiEntryReadDesign(api)
    design$sample <- e2e_match_available_values(design$sample, setdiff(api$choices(b("selected_runs")), ""))
    a$groups <- split(design$sample, design$group)
    a$assign <- function(name, start) {
      a$set(selected_runs = a$groups[[name]], factor1_select = name, factor2_select = "", factor3_select = "",
        replicate_start = start)
      a$click("assign_metadata")
    }
    for (name in names(a$groups)) {
      a$set(new_factor = name)
      a$click("add_factor")
    }
    actions(a)
  })
}

uxnContrast <- function(a) {
  a$set(contrast_group1 = names(a$groups)[[1L]], contrast_group2 = names(a$groups)[[2L]], formula_string = "~ 0 + group")
  a$click("add_contrast")
}

test_that("Assign refuses a starting number that is empty, not whole or below 1, and changes nothing", {
  for (lane_id in uxnLanes) {
    uxnLane(lane_id, function(a) {
      for (name in names(a$groups)) a$assign(name, 1L)
      uxnContrast(a)
      before <- a$save()$design
      expect_false(anyNA(before$replicates), info = lane_id)
      for (bad in names(uxnBad)) {
        info <- paste(lane_id, bad)
        notes <- a$assign(names(a$groups)[[1L]], uxnBad[[bad]])
        expect_true(any(grepl("Starting replicate number must be a whole number of 1 or more", notes, fixed = TRUE)),
          info = info)
        expect_identical(a$save()$design, before, info = info)
      }
      a$assign(names(a$groups)[[1L]], 11L)
      expect_identical(min(a$save()$design$replicates[before$group == names(a$groups)[[1L]]]) + 0, 11, info = lane_id)
    })
  }
})

test_that("Technical replicates refuses a typed number that is empty, not whole or below 1, and changes nothing", {
  for (lane_id in uxnLanes) {
    uxnLane(lane_id, function(a) {
      for (name in names(a$groups)) a$assign(name, 1L)
      uxnContrast(a)
      before <- a$save()$design
      a$set(tech_rep_samples = a$groups[[1L]][1:2], tech_rep_assignment_mode = "manual")
      for (bad in names(uxnBad)) {
        info <- paste(lane_id, bad)
        a$set(manual_replicate_number = uxnBad[[bad]])
        notes <- a$click("assign_tech_reps")
        expect_true(any(grepl("Replicate number must be a whole number of 1 or more", notes, fixed = TRUE)), info = info)
        expect_false(any(grepl("Assigned", notes, fixed = TRUE)), info = info)
        expect_identical(a$save()$design, before, info = info)
      }
      # a whole number still marks the two samples as one
      a$set(manual_replicate_number = 1L)
      expect_true(any(grepl("Assigned 2 samples", a$click("assign_tech_reps"), fixed = TRUE)), info = lane_id)
      after <- a$save()$design
      expect_false(anyNA(after$replicates), info = lane_id)
    })
  }
})
